import hashlib
from subprocess import CompletedProcess
import m4
from contextlib import chdir
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from aggregate import RUN, comparisons, main as aggregate, read_calls, summary
from common import batch, table, S, SPECIES, W, fold, ids, load, metadata, rows, tree_ids
from extract import extract
from fragments import starts
from m4 import complete, fallback, placements
from make_splits import gold_records, read_meta
from freeze import MANIFEST, verify
from run_once import preflight, prepare, reserve, main as run_once
from score import correct, bootstrap, coverage_control, four, risk, verdict
from search import rank, search, threshold


class Guard(unittest.TestCase):
    def test_never_load_forbidden(self) -> None:
        with tempfile.TemporaryDirectory(dir='work') as tmp:
            d = Path(tmp)
            mixed = d/'mixed'
            mixed.write_bytes(b'>a\nXXX\n>b\nYYY\n>c\nZZZ\n')
            m = {i:dict(id=i,taxid=t,eligible=e,length=3,family='F',clan='C',
                        sha256=hashlib.sha256(b'YYY').hexdigest())
                 for i,t,e in [('a','999','1'),('b','3702','1'),('c','3702','0')]}
            with patch('extract.os.pread',wraps=os.pread) as spy:
                for bad in ['a','c']:
                    with self.assertRaises(ValueError):
                        extract(mixed,m,['b',bad],d)
                spy.assert_not_called()
                extract(mixed,m,['b'],d)
                self.assertEqual([(3,7),(3,10)],[c.args[1:] for c in spy.call_args_list])
            self.assertEqual((d/'development.fa').read_bytes(),b'>b\nYYY\n')


    def test_split_guard(self) -> None:
        with self.assertRaises(ValueError):
            load(['foreign'],{'dev':{}})
        with self.assertRaises(ValueError):
            fold('order_test',{})

    def test_manifest(self) -> None:
        meta = read_meta()
        expected = {i for i,x in meta.items() if x['taxid'] in SPECIES and x['eligible']=='1'}
        self.assertEqual(set(ids(S/'development.ids')),expected)
        self.assertFalse(expected.intersection(ids(S/'compilation.ids')+ids(S/'gold.ids')))
        gold = gold_records(meta)
        self.assertEqual(set(ids(S/'gold.ids')),gold.keys())
        self.assertEqual(len({(x['species'],x['gene_id']) for x in gold.values()}),len(gold))
        self.assertFalse({meta[i]['taxid'] for i in ids(S/'compilation.ids')}&{x['taxid'] for x in gold.values()})
        self.assertEqual({meta[i]['taxid'] for i in ids(S/'compilation.ids')}&{'84609','3311','32188'},
                         {'84609','3311','32188'})
        meta.update(gold)
        for row in rows(S/'counts.tsv'):
            f = row['fold']
            q,r = (ids(S/f'{f}.{k}.ids') for k in ('query','ref'))
            self.assertFalse({meta[i]['sha256'] for i in q}.intersection(meta[i]['sha256'] for i in r))
            if f in SPECIES.values():
                self.assertEqual(set(q+r),expected)
            key = 'order' if f.startswith('order_') or '_order' in f else 'taxon_group' if f.startswith('group_') else 'taxid'
            self.assertFalse({meta[i][key] for i in q}.intersection(meta[i][key] for i in r))
            by = {}
            for i in r:
                by.setdefault(meta[i]['family'],set()).add(meta[i]['taxid'])
            freq = [len(by.get(meta[i]['family'],())) for i in q]
            self.assertEqual([int(row[k]) for k in ('n','ref','K','U','K2')],
                             [len(q),len(r),sum(v>0 for v in freq),freq.count(0),sum(v>1 for v in freq)])


    def test_single_fold(self) -> None:
        with tempfile.TemporaryDirectory(dir='work') as tmp, chdir(tmp):
            base = Path('data/named_records')
            data = {i:dict(id=i,sha256=hashlib.sha256(s.encode()).hexdigest(),length=len(s),
                           taxid=i,clan='71',family='CYP71') for i,s in [('a','XX'),('b','YY')]}
            table(base/'records.tsv','id sha256 length taxid clan family',data.values())
            (base/'sequences.fa').write_text('>a\nXX\n>b\nYY\n')
            prepare(Path.cwd(),'order_mock',data,['a'],['b'])
            self.assertEqual(batch()[-1],{'a':'XX','b':'YY'})
            self.assertEqual(rows(W/'routes/domains.tsv')[0]['status'],'skip')
            (W/'batch/fold.fa').write_text('>a\nXY\n>b\nYY\n')
            with self.assertRaises(ValueError):
                batch()

    def test_gates(self) -> None:
        with tempfile.TemporaryDirectory(dir='work') as tmp, chdir(tmp):
            MANIFEST.parent.mkdir()
            files = [dict(path='file',sha256=hashlib.sha256(b'good').hexdigest())]
            table(MANIFEST,'path sha256',files)
            with patch('freeze.inventory',return_value=files),patch('freeze.subprocess.run') as git:
                git.return_value.returncode = 1
                with self.assertRaisesRegex(SystemExit,'No matching'):
                    verify()
                git.side_effect = [CompletedProcess([],0,b'abc'),CompletedProcess([],0,MANIFEST.read_bytes()),
                                   CompletedProcess([],0,b'good')]
                verify()
                MANIFEST.write_text('path\tsha256\nfile\tbad\n')
                with self.assertRaisesRegex(SystemExit,'digest mismatch'):
                    verify()
            table(S/'counts.tsv','fold',[dict(fold='gold_mock')])
            reserve('gold_mock')
            with patch('run_once.ROOT',Path.cwd()),patch('freeze.verify'),patch('run_once.read_meta') as reader:
                with self.assertRaises(FileExistsError):
                    run_once('gold_mock')
                reader.assert_not_called()

    def test_tagged_files(self) -> None:
        digest = hashlib.sha256(b'body').hexdigest()
        files = [dict(path='sample',sha256=digest)]
        with tempfile.TemporaryDirectory(dir='work') as tmp, chdir(tmp), patch('freeze.inventory',return_value=files):
            table(MANIFEST,'path sha256',files)
            commit = CompletedProcess([],0,b'abc\n')
            manifest = CompletedProcess([],0,MANIFEST.read_bytes())
            for blob,error in [(CompletedProcess([],1),'Missing frozen blob'),
                               (CompletedProcess([],0,b'wrong'),'Frozen digest mismatch')]:
                with patch('freeze.subprocess.run',side_effect=[commit,manifest,blob]) as git:
                    with self.assertRaisesRegex(SystemExit,error):
                        verify()
                    self.assertEqual(git.call_args.args[0],['git','cat-file','blob','abc:sample'])

    def test_preflight(self) -> None:
        local = ['Python 3.15.2','blastp: 2.17.0+','makeblastdb: 2.17.0+','v7.526 (date)',
                 '# HMMER 3.4 (date)','# HMMER 3.4 (date)']
        remote = ('Python 3.14.4\nv7.526 (date)\nIQ-TREE version 3.1.3\nRAxML-NG v. 2.0.4 released\n'
                  'EPA-ng v0.3.8\n12.00 4.00 2.00 1/512 98\nMem: 122 80 6 1 36 30\n')
        with patch('run_once.shutil.which',return_value='ok'),patch('builtins.print'):
            with patch('run_once.subprocess.check_output',side_effect=local):
                preflight(local_only=True)
            with patch('run_once.subprocess.check_output',side_effect=local+[remote]):
                preflight()
            for bad in [remote.replace('12.00','12.01'),remote.replace('36 30','36 29'),
                        remote.replace('v0.3.8','v0.3.80'),remote.replace('v7.526',''),'',OSError('ssh')]:
                with patch('run_once.subprocess.check_output',side_effect=local+[bad]):
                    with self.assertRaises((SystemExit,OSError)):
                        preflight()
            for bad in [FileNotFoundError('blastp'),'blastp: 2.17.1+']:
                with patch('run_once.subprocess.check_output',side_effect=local[:1]+[bad]):
                    with self.assertRaises((SystemExit,OSError)):
                        preflight(local_only=True)

    def test_preflight_before_reserve(self) -> None:
        with tempfile.TemporaryDirectory(dir='work') as tmp, chdir(tmp), patch('run_once.ROOT',Path.cwd()), \
                patch('freeze.verify'), patch('run_once.preflight',side_effect=SystemExit('offline')) as check, \
                patch('run_once.reserve') as reserve_mock, patch('run_once.execute') as run:
            table(S/'counts.tsv','fold',[dict(fold='order_mock')])
            for name in ['order_mock','coverage_order_mock']:
                with self.assertRaisesRegex(SystemExit,'offline'):
                    run_once(name)
                check.assert_called_with(local_only=name.startswith('coverage_'))
            reserve_mock.assert_not_called()
            run.assert_not_called()
            self.assertFalse(Path('work/test_run').exists())


class Aggregation(unittest.TestCase):
    def setUp(self) -> None:
        tmp = self.enterContext(tempfile.TemporaryDirectory(dir='work'))
        self.enterContext(chdir(tmp))
        self.enterContext(patch('freeze.verify'))
        self.meta = {'q':dict(family='CYP71',taxid='1'),'u':dict(family='CYP72',taxid='2'),
                     'r':dict(family='CYP71',taxid='3'),'g':dict(family='CYP71',grade='A',taxid='4')}
        self.enterContext(patch('aggregate.read_meta',return_value=self.meta))
        self.enterContext(patch('aggregate.gold_records',return_value={}))
        table(Path('methods/benchmark/gold.tsv'),'code tier',[dict(code='mock',tier='A')])
        names = ['order_mock','order_mock.all','gold_mock','gold_mock.all','group_other']
        table(S/'counts.tsv','fold',(dict(fold=f) for f in names))
        for f in names:
            queries = ['g'] if f.startswith('gold_') else ['q','u']
            (S/f'{f}.query.ids').write_text('\n'.join(queries)+'\n')
            (S/f'{f}.ref.ids').write_text('r\n')
            table(RUN/f/W/'routes/domains.tsv','id status',
                  (dict(id=q,status='ok' if q=='g' else 'skip') for q in queries))
            data = []
            for q in queries:
                for tag in (('full','start','mid','end') if q=='g' else ('full',)):
                    for k in ('M1','M2','M2_40','M3','M4'):
                        if tag!='full' and k=='M1':
                            continue
                        data.append(dict(fold=f,method=k,input=tag,parent=q,query=q if tag=='full' else q+'__'+tag,
                                         known=int(q!='u'),right=int(k!='M1' and q!='u'),clan_right=1))
            table(RUN/f/'results/calls.tsv',' '.join(data[0]),data)
        (S/'order_mock.K2.ids').write_text('q\n')
        self.control = RUN/'coverage_order_mock/control.tsv'
        table(self.control,'fold draw query full right',
              (dict(fold='order_mock',draw=i,query='q',full=1,right=0) for i in range(1,21)))

    def test_bad_fold_blocks_all_output(self) -> None:
        for f in ('order_mock','order_mock.all','gold_mock','gold_mock.all','group_other'):
            path = RUN/f/'results/calls.tsv'
            data = rows(path)
            fields = ' '.join(data[0])
            for bad in [data[:-1],data+[data[0]],data[:-1]+[data[0]],[dict(data[0],fold='other')]+data[1:],
                        [x for x in data if x['method']!='M2'],[x for x in data if x['method']!='M3']]:
                table(path,fields,bad)
                with self.assertRaises(ValueError):
                    aggregate()
                self.assertEqual(list(RUN.glob('*.tsv')),[])
            table(path,fields,data)

    def test_fragment_scope(self) -> None:
        path = RUN/'gold_mock/results/calls.tsv'
        data = rows(path)
        for grade in ('A','B','C'):
            self.meta['g']['grade'] = grade
            self.assertEqual(len(read_calls('gold_mock',self.meta)[0]),17)
        self.meta['g']['grade'] = 'unverified'
        with self.assertRaises(ValueError):
            read_calls('gold_mock',self.meta)
        domains = RUN/'gold_mock'/W/'routes/domains.tsv'
        table(domains,'id status',[dict(id='g',status='skip')])
        table(path,' '.join(data[0]),[x for x in data if x['input']=='full'])
        self.assertEqual(len(read_calls('gold_mock',self.meta)[0]),5)
        self.meta['g']['grade'] = 'A'
        with self.assertRaisesRegex(ValueError,'unexpected domain status'):
            read_calls('gold_mock',self.meta)
        table(domains,'id status',[dict(id='g',status='ok')])
        with self.assertRaisesRegex(ValueError,'missing 12 calls'):
            read_calls('gold_mock',self.meta)

    def test_unevaluable_fragments(self) -> None:
        path = RUN/'gold_mock/results/calls.tsv'
        data = rows(path)
        domains = RUN/'gold_mock'/W/'routes/domains.tsv'
        (S/'gold_mock.query.ids').write_text('g\na\nb\n')
        self.meta.update(a=self.meta['g'],b=self.meta['g'])
        table(domains,'id status',[dict(id='g',status='ok'),dict(id='a',status='no_domain'),dict(id='b',status='short')])
        data += [dict(x,query=i,parent=i) for i in ('a','b') for x in data if x['input']=='full']
        fields = ' '.join(data[0])
        table(path,fields,data)
        aggregate()
        counts = {x['fold']:x for x in rows(RUN/'fragment_status.tsv')}
        self.assertEqual(counts['gold_mock'],dict(fold='gold_mock',n='3',ok='1',no_domain='1',short='1',skip='0'))
        self.assertEqual(counts['gold_mock.all']['no_domain'],'0')
        totals = {x['input']:x['n'] for x in rows(RUN/'gold_AB.tsv') if x['method']=='M2' and x['metric']=='end'}
        self.assertEqual(totals,dict(full='3',start='1',mid='1',end='1'))
        frag = next(x for x in data if x['input']=='start')
        for bad in [data[:-1],[x for x in data if x!=frag]]+[
                data+[dict(frag,parent=i,query=i+'__start')] for i in ('a','b')]:
            table(path,fields,bad)
            with self.assertRaises(ValueError):
                aggregate()

    def test_domain_manifest(self) -> None:
        for ids_status in [[],[('g','unknown')],[('other','ok')],[('g','ok'),('g','ok')]]:
            table(RUN/'gold_mock'/W/'routes/domains.tsv','id status',
                  (dict(id=i,status=s) for i,s in ids_status))
            with self.assertRaisesRegex(ValueError,'Invalid domain manifest'):
                aggregate()
            self.assertFalse(list(RUN.glob('*.tsv')))

    def test_bad_controls_block_all_output(self) -> None:
        data = rows(self.control)
        for bad in [data[:-1],data+[data[0]],data[:-1]+[data[0]]]+[
                [dict(data[0],**change)]+data[1:] for change in
                [dict(full=0),dict(draw=0),dict(draw=21),dict(query='u'),dict(fold='other')]]:
            table(self.control,' '.join(data[0]),bad)
            with self.assertRaises(ValueError):
                aggregate()
            self.assertEqual(list(RUN.glob('*.tsv')),[])

    def test_primary_intervals(self) -> None:
        aggregate()
        stats = rows(RUN/'bootstrap.tsv')
        self.assertEqual([(x['metric'],x['method'],x['baseline']) for x in stats],
                         [('known','M3','M2'),('known','M4','M2'),('end','M2','M1')])
        self.assertEqual([x['verdict'] for x in stats],['equivalent','equivalent',''])
        self.assertEqual([float(stats[2][k]) for k in ('delta','lo','hi')],[.5,.5,.5])
        self.assertEqual(rows(RUN/'coverage_bootstrap.tsv')[0]['verdict'],'better')
        self.assertFalse((RUN/'bootstrap.all.tsv').exists())
        data = rows(RUN/'order_mock/results/calls.tsv')
        for side in ('M2','M3','M4','M1'):
            with self.assertRaisesRegex(ValueError,'unpaired'):
                comparisons(['order_mock'],{'order_mock':[x for x in data if x['method']!=side]})


class Cases(unittest.TestCase):
    def test_weighting(self) -> None:
        m = {i:dict(taxid=sp) for i,sp in zip('abcd','1123')}
        data = [dict(method='M2',input='full',fold=f,parent=i,right=int(i=='d'),clan_right=1,known=1)
                for i,f in zip('abcd','AAAB')]
        result = summary(data,m)[0]
        self.assertEqual((result['micro'],result['macro'],result['species_equal']),(1/4,1/2,1/3))

    def test_m4_scoring(self) -> None:
        for code,want in [('outside_tree',(1,1)),('low_lwr',(0,1)),('tool_error',(0,0)),
                          ('no_placement',(0,0)),('no_second',(0,0)),('no_hit',(0,0)),('empty_ref',(0,0))]:
            self.assertEqual(correct(dict(code=code,family='F',clan='C'),'F','C'),want)

    def test_ranking(self) -> None:
        self.assertEqual(rank('q',[])['code'],'no_hit')
        a = (-100,0.1,'a','F','71',40)
        b = (-100,0.1,'b','G','71',39)
        c = (-100,0.01,'c','G','71',39)
        self.assertEqual(rank('q',[a,a])['code'],'no_second')
        hit = rank('q',[b,a])
        self.assertEqual((hit['best'],hit['tie'],hit['gap']),('a',1,0))
        self.assertEqual(threshold(hit)['code'],'ok')
        tied = rank('q',[a,b,c])
        self.assertEqual(tied['best'],'c')
        self.assertEqual(threshold(tied)['code'],'below40')
        self.assertEqual(rank('q',[a,(-80,1,'b','G','71',35)])['gap'],0.2)

    def test_failures(self) -> None:
        with tempfile.TemporaryDirectory(dir='work') as tmp:
            d = Path(tmp)
            for method in ('M1','M2','M3'):
                self.assertEqual(search(d,method,{},dict(q='Y'),{})[0]['code'],'empty_ref')
                with patch('search.sp.run',side_effect=OSError('synthetic')):
                    x = search(d,method,dict(a='X'),dict(q='Y'),{'a':dict(family='CYP1',clan='71')})
                    self.assertEqual(x[0]['code'],'tool_error')
        self.assertEqual(complete({'q':'X'},{},'71')['q']['code'],'no_placement')
        self.assertEqual(tree_ids(['a'],{'a':dict(clan='71',family='CYP1')},'71'),([],[]))
        self.assertEqual(fallback(dict(code='ok',family='CYP1'))['code'],'outside_tree')

    def test_placement_failure_scope(self) -> None:
        queries = {'q':'FAKE','q__mid':'AKE'}
        def fake_run(d: Path, tool: Path, *args: str, **kwargs: str) -> None:
            if (tool.name=='raxml-ng' and failure=='eval') or (tool.name=='mafft' and d.name==failure):
                raise OSError('simulated failure')
            if tool.name=='epa-ng':
                (d/'epa_result.jplace').write_text('{}')

        for failure,want in [('full',['tool_error','ok']),('frag',['ok','tool_error']),
                             ('eval',['tool_error','tool_error']),('build',['tool_error','tool_error'])]:
            with self.subTest(failure=failure),tempfile.TemporaryDirectory(dir='work') as tmp,chdir(tmp):
                table(W/'routes/mock.M2.tsv','query code clan',
                      (dict(query=q,code='ok',clan='71') for q in queries))
                (W/'routes/mode').write_text('fast')
                bundle = ('mock',{'r':dict(family='CYP71')},['q'],['r'],dict(queries,r='REF'))
                build = OSError('tree failed') if failure=='build' else lambda d,*args:d.mkdir(parents=True)
                good = 'q' if failure=='frag' else 'q__mid'
                call = dict(query=good,clan='71',family='CYP71',code='ok',mode='tree',score=1)
                with patch('m4.read_batch',return_value=bundle),patch('m4.add_fragments',return_value=queries), \
                        patch('m4.tree_ids',return_value=(['r'],[])),patch('m4.build',side_effect=build), \
                        patch('m4.run',side_effect=fake_run),patch('m4.helpers.apply'), \
                        patch('m4.helpers.read_fa',return_value={good:'FAKE'}),patch('builtins.print'), \
                        patch('m4.placements',return_value={good:call}):
                    m4.main('--batch')
                data = rows(W/'m4/mock/calls.tsv')
                self.assertEqual([x['code'] for x in data],want)
                if 'ok' in want:
                    self.assertEqual(data[want.index('ok')]['family'],'CYP71')

    def test_placement(self) -> None:
        ref = dict(a='CYP71',b='CYP71',c='CYP72',d='CYP86')
        j = dict(tree='((a:1{0},b:1{1}):1{2},c:1{3},d:1{4});',
                 fields=['edge_num','like_weight_ratio'],
                 placements=[dict(n=['q'],p=[[0,.3],[2,.5],[3,.2]]),
                             dict(nm=[['r',1]],p=[[2,.79],[4,.21]])])
        x = placements(j,ref,{'c','d'},'71')
        self.assertEqual(x['q']['family'],'CYP71')
        self.assertEqual(x['r']['code'],'low_lwr')
        self.assertEqual(x['r']['unlabelled'],.21)

    def test_coverage_control(self) -> None:
        pairs,stats = coverage_control({'A':{'q':1}},[{'A':{'q':0}}]*20)
        self.assertEqual((len(pairs),stats['folds'],stats['verdict']),(20,1,'better'))
        with self.assertRaises(ValueError):
            coverage_control({'A':{'q':1}},[{'A':{'z':0}}]*20)

    def test_fragments_and_score(self) -> None:
        self.assertEqual(starts(4,112),{})
        self.assertEqual(starts(4,113),dict(start=4,mid=4,end=4))
        self.assertEqual(starts(4,116),dict(start=4,mid=5,end=7))
        self.assertEqual(four({'q':1},{'q':0})['a_only'],1)
        with self.assertRaises(ValueError):
            four({'q':1},{'r':1})
        for lo,hi,result in [(-.01,.01,'equivalent'),(.02,.03,'better'),
                             (-.02,-.01,'worse'),(0,.03,'inconclusive')]:
            self.assertEqual(verdict(lo,hi),result)
        self.assertEqual(bootstrap({'a':[0]*3,'b':[0]*5})['verdict'],'equivalent')
        data = [dict(input='full',method='M2',known=i,right=i,identity='54',gap='.3',code='ok') for i in [0,1]]
        curve = risk(data)
        self.assertEqual(len(curve),4)
        self.assertEqual([x['risk'] for x in curve],[.5,.5,0,0])


if __name__=='__main__':
    unittest.main()
