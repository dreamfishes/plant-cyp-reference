"""One frozen split per invocation. A failed attempt retains its reservation."""
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from contextlib import chdir
from pathlib import Path
from tempfile import TemporaryDirectory

from common import FIELDS, S, batch, SPECIES, W, fasta, ids, rows, table
from extract import selected
from fragments import domains
from make_splits import BASE, EXT, exclude, gold_records, read_meta

ROOT = Path(__file__).resolve().parents[2]


def preflight(local_only: bool=False) -> None:
    versions = {(x['machine'],x['tool']):x['version'] for x in rows(ROOT/'protocol/tools_v3.tsv')}

    def check(machine: str, tool: str, pattern: str, output: str) -> None:
        match = re.search(pattern,output,re.MULTILINE)
        actual = match[1] if match else 'unknown'
        expected = versions[machine,tool]
        if actual!=expected:
            raise SystemExit(f'{machine} {tool} expected {expected}, got {actual}')

    for tool,cmd,pattern in [
            ('Python',[sys.executable,'--version'],r'^Python (\S+)'),
            ('blastp',['blastp','-version'],r'^blastp: (\S+)'),
            ('makeblastdb',['makeblastdb','-version'],r'^makeblastdb: (\S+)'),
            ('MAFFT',['mafft','--version'],r'^v(\S+)'),
            ('hmmsearch',['hmmsearch','-h'],r'^# HMMER (\S+)'),
            ('hmmbuild',['hmmbuild','-h'],r'^# HMMER (\S+)')]:
        output = subprocess.check_output(cmd,text=True,stderr=subprocess.STDOUT)
        check('Mac',tool,pattern,output)
    check('Mac','Pfam',r'^ACC\s+(\S+)',(ROOT/'data/raw/PF00067.hmm').read_text())
    if local_only:
        return
    for program in ('bash','ssh','rsync'):
        if not shutil.which(program):
            raise SystemExit(f'Mac missing {program}')
    output = subprocess.check_output(['bash',ROOT/'methods/benchmark/workstation.sh','preflight'],text=True)
    check('5090','Python',r'^Python (\S+)',output)
    check('5090','MAFFT',r'^v(\S+)',output)
    check('5090','IQ-TREE',r'^IQ-TREE version (\S+)',output)
    check('5090','RAxML-NG',r'^RAxML-NG v\. (\S+)',output)
    check('5090','EPA-ng',r'^EPA-ng v(\S+)',output)
    load = re.search(r'^(\d+\.\d+) [\d.]+ [\d.]+ \d+/\d+ ',output,re.MULTILINE)
    mem = re.search(r'^Mem:(?:\s+\d+){5}\s+(\d+)',output,re.MULTILINE)
    if not load or not mem or float(load[1])>12 or int(mem[1])<30:
        raise SystemExit('5090 resources unavailable\n'+output)
    print(f'Preflight passed, 5090 load {load[1]}, available {mem[1]} GiB',flush=True)


def reserve(name: str) -> Path:
    dest = Path('work/test_run')/name
    dest.mkdir(parents=True,exist_ok=False)
    return dest


def prepare(source_root: Path, name: str, m: dict, q: list, r: list) -> None:
    if exclude(set(q),set(r),m)!=set(r):
        raise ValueError('Forbidden reference overlap')
    b = W/'batch'
    b.mkdir(parents=True)
    (b/'name').write_text(name)
    for part,group in [('query',q),('ref',r)]:
        (b/f'{part}.ids').write_text(''.join(i+'\n' for i in group))
    fields = 'id taxid family clan sha256'
    table(b/'meta.tsv',fields,({k:m[i][k] for k in fields.split()} for i in q+r))
    source = BASE
    if 'gold' in m[q[0]]:
        source = EXT/m[q[0]]['gold']
    with (b/'fold.fa').open('wb') as out:
        for folder,group in [(source,q),(BASE,r)]:
            folder = source_root/folder
            index = {x['id']:x for x in rows(folder/'records.tsv')}
            for i,seq in selected(folder/'sequences.fa',index,group):
                out.write(f'>{i}\n'.encode()+seq+b'\n')
    _,_,_,_,seq = batch()
    (W/'routes').mkdir()
    (W/'routes/mode').write_text('fast\n')
    if m[q[0]].get('grade') in ('A','B','C'):
        query = {i:seq[i] for i in q}
        fasta(b/'query.fa',query)
        domains(query,b/'query.fa')
    else:
        table(W/'routes/domains.tsv','id status start mid end',(dict(id=i,status='skip') for i in q))


def execute(dest: Path, name: str, m: dict, q: list, r: list) -> None:
    # Input selection uses the source tables. All subprocesses use the isolated copy.
    source_root = Path.cwd()
    with chdir(dest):
        shutil.copytree(ROOT/'methods/benchmark','methods/benchmark',ignore=shutil.ignore_patterns('__pycache__'))
        for script in ('helpers.py','evaluate.py'):
            shutil.copy(ROOT/'methods'/script,'methods')
        Path('data/raw').mkdir(parents=True)
        shutil.copy(ROOT/'data/raw/PF00067.hmm','data/raw')
        prepare(source_root,name,m,q,r)
        def mac(method: str) -> None:
            subprocess.run([sys.executable,'methods/benchmark/search.py',method,'--batch'],check=True)
        with ThreadPoolExecutor(3) as workers:
            jobs = {k:workers.submit(mac,k) for k in ('M1','M2','M3')}
            jobs['M2'].result()
            subprocess.run(['bash','methods/benchmark/workstation.sh','m4'],check=True)
            for job in jobs.values():
                job.result()
        subprocess.run([sys.executable,'methods/benchmark/score.py','--batch'],check=True)


def control(name: str, m: dict) -> None:
    # Each reduced reference is searched anew. The full arm already ran in the order fold.
    from search import search
    from score import correct
    fold = name.removeprefix('coverage_')
    k2 = set(ids(S/f'{fold}.K2.ids'))
    draws = [x for x in rows(S/'coverage.tsv') if x['fold']==fold]
    with chdir(Path('work/test_run')/fold):
        base,meta,q,r,seq = batch()
        full = {x['query']:x['right'] for x in rows(Path('results/calls.tsv')) if x['method']=='M2'}
    if (base!=fold or not k2<=full.keys() or q!=ids(S/f'{fold}.query.ids') or r!=ids(S/f'{fold}.ref.ids')
            or any(meta[i]['sha256']!=m[i]['sha256'] for i in q+r)):
        raise ValueError('Full arm mismatch')
    dest = reserve(name)
    result = []
    for x in draws:
        drop = set(x['remove_ids'].split(','))
        ref = {i:seq[i] for i in r if i not in drop}
        query = {i:seq[i] for i in x['query_ids'].split(',')}
        with TemporaryDirectory(dir=dest) as tmp:
            calls = search(Path(tmp),'M2',ref,query,m)
            if any(c['code']=='tool_error' for c in calls):
                shutil.copy(Path(tmp)/'tools.log',dest/f"{x['family']}_{x['draw']}.log")
        for c in calls:
            i = c['query']
            right,_ = correct(c,m[i]['family'],m[i]['clan'])
            result.append(dict(fold=fold,draw=x['draw'],full=full[i],right=right,**c))
    if len(result)!=20*len(k2) or {(int(x['draw']),x['query']) for x in result}!={(d,i) for d in range(1,21) for i in k2}:
        raise ValueError('Incomplete control')
    table(dest/'control.tsv','fold draw full right '+FIELDS,result)


def main(name: str) -> None:
    from freeze import verify
    if Path.cwd()!=ROOT:
        raise SystemExit('Run from the repository root')
    verify()
    allowed = {x['fold'] for x in rows(S/'counts.tsv')}-set(SPECIES.values())
    controls = {'coverage_'+x for x in allowed if x.startswith('order_') and '.' not in x}
    if name not in allowed|controls:
        raise ValueError('Unknown test fold')
    if (Path('work/test_run')/name).exists():
        raise FileExistsError(name)
    preflight(local_only=name in controls)
    if name in controls:
        return control(name,read_meta())
    m = read_meta()
    m.update(gold_records(m))
    q,r = (ids(S/f'{name}.{part}.ids') for part in ('query','ref'))
    execute(reserve(name),name,m,q,r)


if __name__=='__main__':
    main(*sys.argv[1:])
