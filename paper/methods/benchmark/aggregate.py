"""Read completed folds only. No retrieval, placement or sequence input."""
from collections import defaultdict
from pathlib import Path
from statistics import mean

from common import S, SPECIES, W, ids, rows, table
from make_splits import GOLD, gold_records, read_meta
from score import METHODS, TAGS, bootstrap, coverage_control, domain_status, fragment_counts, ratio

RUN = Path('work/test_run')


def summary(data: list, m: dict) -> list:
    groups = defaultdict(list)
    for x in data:
        groups[x['method'],x['input']].append(x)
    result = []
    for (method,tag),g in groups.items():
        for metric,key in [('known','right'),('end','right'),('clan','clan_right'),('coverage','known')]:
            folds,species = defaultdict(list),defaultdict(list)
            for x in g:
                if metric=='known' and not int(x['known']):
                    continue
                folds[x['fold']].append(int(x[key]))
                species[m[x['parent']]['taxid']].append(int(x[key]))
            n = sum(map(len,folds.values()))
            hits = sum(map(sum,folds.values()))
            result.append(dict(method=method,input=tag,metric=metric,n=n,hits=hits,micro=ratio(hits,n),
                               macro=mean(map(mean,folds.values())) if folds else 'NA',
                               species_equal=mean(map(mean,species.values())) if species else 'NA'))
    return result


def read_calls(fold: str, m: dict) -> tuple[list,dict]:
    expected = set()
    families = {m[i]['family'] for i in ids(S/f'{fold}.ref.ids')}
    parents = ids(S/f'{fold}.query.ids')
    status = domain_status(RUN/fold/W/'routes/domains.tsv',set(parents))
    for i in parents:
        planned = m[i].get('grade') in ('A','B','C')
        if planned!=(status[i]!='skip'):
            raise ValueError(f'{fold}: unexpected domain status for {i}')
        tags = TAGS if status[i]=='ok' else ('full',)
        for tag in tags:
            q = i if tag=='full' else i+'__'+tag
            for method in METHODS if tag=='full' else METHODS[1:]:
                expected.add((method,q,i,tag))
    data = rows(RUN/fold/'results/calls.tsv')
    for x in data:
        key = (x['method'],x['query'],x['parent'],x['input'])
        if x['fold']!=fold or key not in expected:
            raise ValueError(f'{fold}: unexpected or duplicate call {x["fold"]} {key}')
        expected.remove(key)
        known = str(int(m[x['parent']]['family'] in families))
        if x['known']!=known or x['right'] not in ('0','1') or x['clan_right'] not in ('0','1'):
            raise ValueError(f'{fold}: invalid indicators {key}')
    if expected:
        raise ValueError(f'{fold}: missing {len(expected)} calls, including {min(expected)}')
    return data,fragment_counts(fold,parents,status)


def controls(orders: list, calls: dict) -> tuple[dict,list]:
    full = {}
    draws = [{f:{} for f in orders} for _ in range(20)]
    for f in orders:
        k2 = set(ids(S/f'{f}.K2.ids'))
        full[f] = {x['query']:int(x['right']) for x in calls[f] if x['method']=='M2' and x['query'] in k2}
        if full[f].keys()!=k2:
            raise ValueError(f'{f}: missing full M2 arm')
        expected = {(i,j) for i in k2 for j in range(1,21)}
        for x in rows(RUN/('coverage_'+f)/'control.tsv'):
            i,j = x['query'],int(x['draw'])
            if (x['fold']!=f or (i,j) not in expected or x['full']!=str(full[f][i])
                    or x['right'] not in ('0','1')):
                raise ValueError(f'{f}: invalid or duplicate control {i} draw {j}')
            expected.remove((i,j))
            draws[j-1][f][i] = int(x['right'])
        if expected:
            raise ValueError(f'{f}: missing control {min(expected)}')
    return full,draws


def comparisons(orders: list, calls: dict) -> list:
    tests = []
    for metric,method,baseline in [('known','M3','M2'),('known','M4','M2'),('end','M2','M1')]:
        diffs = {}
        for f in orders:
            a,b = [{x['query']:int(x['right']) for x in calls[f] if x['method']==k
                    and x['input']=='full' and (metric=='end' or x['known']=='1')} for k in (method,baseline)]
            if a.keys()!=b.keys():
                raise ValueError(f'{f}: unpaired {method} and {baseline}')
            diffs[f] = [a[i]-b[i] for i in a]
        stats = bootstrap(diffs)
        if metric=='end':
            stats.pop('verdict',None)
            stats.pop('deletion_changes',None)
        tests.append(dict(metric=metric,method=method,baseline=baseline,**stats))
    return tests


def main() -> None:
    from freeze import verify
    verify()
    m = read_meta()
    m.update(gold_records(m))
    names = [x['fold'] for x in rows(S/'counts.tsv') if x['fold'] not in SPECIES.values()]
    orders = [f for f in names if f.startswith('order_') and '.' not in f]
    gold = ['gold_'+x['code'] for x in rows(GOLD) if x['tier'] in ('A','B')]
    # Validate every test fold, including those only reported individually, before writing.
    calls,counts = {},[]
    for f in names:
        calls[f],count = read_calls(f,m)
        counts.append(count)
    full,draws = controls(orders,calls)
    tests = comparisons(orders,calls)
    paired,stats = coverage_control(full,draws)
    for label,folds in [('orders',orders),('gold_AB',gold)]:
        for suffix in ('','.all'):
            data = [x for f in folds for x in calls[f+suffix]]
            table(RUN/(label+suffix+'.tsv'),'method input metric n hits micro macro species_equal',summary(data,m))
    table(RUN/'fragment_status.tsv','fold n ok no_domain short skip',counts)
    table(RUN/'bootstrap.tsv','metric method baseline folds delta lo hi verdict deletion_changes',tests)
    table(RUN/'coverage_pairs.tsv',' '.join(paired[0]),paired)
    table(RUN/'coverage_bootstrap.tsv',' '.join(stats),[stats])


if __name__=='__main__':
    main()
