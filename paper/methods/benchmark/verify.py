"""Cross-check published development tables without reloading any proteins."""
from collections import Counter, defaultdict
from statistics import mean
import sys

from common import D, OUT, S, SPECIES, W, ids, rows


def main() -> None:
    if sys.argv[1:] not in ([],['--mac-only']):
        raise SystemExit('verify.py [--mac-only]')
    methods = {'M1','M2','M2_40','M3'} if sys.argv[1:] else {'M1','M2','M2_40','M3','M4'}
    dev = set(ids(S/'development.ids'))
    by = {r['id']:r for r in rows(D/'meta.tsv')}
    assert set(by)==dev
    calls = rows(OUT/'calls.tsv')
    unique = {(r['method'],r['query']) for r in calls}
    domains = {r['id']:r for r in rows(W/'routes/domains.tsv')}
    assert set(domains)==dev
    n_frag = sum(x['status']=='ok' for x in domains.values())*3
    assert len(unique)==len(calls)==len(dev)*len(methods)+n_frag*(len(methods)-1)
    groups = defaultdict(list)
    for x in calls:
        p = x['parent']
        assert p in dev and SPECIES[by[p]['taxid']]==x['fold']
        assert x['truth']==by[p]['family']
        assert int(x['right'])==(x['code'] in ('ok','outside_tree') and x['truth']==x['family'])
        assert int(x['clan_right'])==(x['code'] in ('ok','outside_tree','low_lwr','below40') and x['true_clan']==x['clan'])
        groups[x['fold'],x['method'],x['input']].append(x)
    for name in SPECIES.values():
        r = ids(S/f'{name}.ref.ids')
        families = {by[i]['family'] for i in r}
        for x in groups[name,'M2','full']:
            assert (x['truth'] in families)==bool(int(x['known']))
    if 'M4' in methods:
        paired = rows(OUT/'tree_pairs.tsv')
        tree = {x['query']:x for x in calls if x['method']=='M4' and x['mode']=='tree'}
        blast = {x['query']:x for x in calls if x['method']=='M2'}
        assert len(paired)==len(tree) and {x['query'] for x in paired}==tree.keys()
        for x in paired:
            i = x['query']
            assert x['m2_right']==blast[i]['right'] and x['m4_right']==tree[i]['right']
    accuracy = rows(OUT/'accuracy.tsv')
    assert len(groups)==len(accuracy)
    for a in accuracy:
        g = groups[a['fold'],a['method'],a['input']]
        assert len(g)==int(a['n'])
        assert sum(x['right']=='1' for x in g)==int(a['hits'])
        assert sum(x['known']=='1' for x in g)==int(a['K'])
    for p in rows(OUT/'pairs.tsv')+rows(OUT/'fragments.tsv'):
        assert sum(int(p[k]) for k in ('both','a_only','b_only','neither'))==int(p['n'])
    for b in rows(OUT/'bootstrap.tsv'):
        pairs = [x for x in rows(OUT/'pairs.tsv') if all(x[k]==b[k] for k in ('a','b','input','metric')) and int(x['n'])]
        if pairs:
            delta = mean((int(x['b_only'])-int(x['a_only']))/int(x['n']) for x in pairs)
            assert abs(delta-float(b['delta']))<1e-10
    sample = rows(OUT/'atlas50.tsv')
    assert len(sample)==len({x['id'] for x in sample})==50
    wrong = {x['parent'] for x in calls if x['input']=='full' and x['method']=='M2'
             and x['known']=='1' and x['right']=='0'}
    chosen = {x['id'] for x in sample if x['reason']=='known_error'}
    assert chosen<=wrong and len(chosen)==min(50,len(wrong))
    usage = rows(OUT/'usage.tsv')
    assert len(usage)==10*len(methods)
    assert {(x['fold'],x['method']) for x in usage}=={(f,m) for f in SPECIES.values() for m in methods}
    assert all(float(x['seconds'])>=0 and float(x['peak_MiB'])>0 for x in usage)
    for t in (rows(OUT/'timing.tsv') if 'M4' in methods else []):
        seconds = (float(t['align_trim_s'])+float(t['tree_s']))*(int(t['target'])/int(t['n']))**2
        assert abs(seconds-float(t['estimate_s']))<0.001 and (seconds<=10800)==bool(int(t['allowed']))
    assert not any(x['code']=='tool_error' for x in calls), 'Tool failures recorded. Inspect logs.'
    print(len(calls),'unique calls',Counter(x['code'] for x in calls))


if __name__=='__main__':
    main()
