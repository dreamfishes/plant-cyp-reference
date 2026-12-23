"""Exploratory: M2 with the whole reference, one group file, or representatives; the query's order is always removed.

python3 methods/reference_files/compare.py      (about ten minutes; writes results/reference_files/)
Each query is searched once against the whole reference. The other references are subsets of it, and a blastp bit score
does not depend on the rest of the database, so their hits are read from the same table (checked directly on one order).
"""
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from pick import closeness, representatives
from strict import strict

from common import S, SPECIES, ids, rows, table  # noqa: E402  (path set by strict)
from make_splits import exclude, read_meta
from search import rank, search

OUT = Path('results/reference_files')
W = Path('work/reference_files/m2')
GROUPS = {'angiosperm': 'angiosperm', 'gymnosperm': 'gymnosperm'}


def part(x: dict) -> str:
    return GROUPS.get(x['taxon_group'], 'nonseed')


def whole(a: tuple) -> list:
    """One block of queries through the M2 code of methods/benchmark, then its hit table."""
    fold, n, ref, query, meta = a
    d = W/fold/str(n)
    if not (d/'done').exists():      # a finished block is not searched again
        search(d, 'M2', ref, query, meta)
        (d/'done').touch()
    hits = defaultdict(list)
    for line in (d/'hits').read_text().splitlines():
        q, s, b, e, k, w = line.split()
        hits[q].append((-float(b), float(e), s, meta[s]['family'], meta[s]['clan'], 100*int(k)/int(w)))
    return [(fold, q, hits[q]) for q in query]


def main() -> None:
    recs = strict()
    m = read_meta()
    for i in recs:
        m[i] = recs[i]
    lines = Path('data/named_records/sequences.fa').read_text().splitlines()
    seq = {h[1:]: s for h, s in zip(lines[::2], lines[1::2], strict=True)}
    folds = {}
    for f in sorted(S.glob('order_*.query.ids')):
        if '.all.' not in f.name:
            name = f.name.removesuffix('.query.ids')
            folds[name] = ids(f), set(ids(S/f'{name}.ref.ids'))
    dev = defaultdict(set)
    for i in ids(S/'development.ids'):
        if m[i]['taxon_group'] == 'angiosperm':
            dev[m[i]['order']].add(i)
    for o, q in sorted(dev.items()):
        folds['dev_'+o] = sorted(q), exclude(q, {i for i in recs if recs[i]['order'] != o}, m)
    saved = W/'pairs.json'
    if not saved.exists():
        W.mkdir(parents=True, exist_ok=True)
        saved.write_text(json.dumps([[*k, v] for k, v in closeness(recs).items()]))
    pairs = {(a, b): v for a, b, v in json.loads(saved.read_text())}
    public = {x['id'] for x in rows(OUT/'open_copies.tsv') if x['status'] in ('open_exact', 'cc_by_source')}
    completed = set(recs) - {x['id'] for x in rows(OUT/'still_missing.tsv')}
    shipped, shipped_full = (set(representatives(v, recs, pairs)) for v in (sorted(public), recs))
    jobs, refs = [], {}
    for fold, (q, ref) in folds.items():
        group = {part(m[i]) for i in q}
        assert len(group) == 1 and not {m[i]['order'] for i in q} & {m[i]['order'] for i in ref}, fold
        near = {i for i in ref if part(m[i]) in group}
        refs[fold] = dict(full=ref, public=ref & public, completed=ref & completed, same_group_full=near, same_group_public=near & public,
                          representatives_public=set(representatives(sorted(ref & public), recs, pairs)), shipped_representatives=shipped & ref,
                          representatives_full=set(representatives(sorted(ref), recs, pairs)), shipped_representatives_full=shipped_full & ref)
        meta = {i: dict(family=m[i]['family'], clan=m[i]['clan']) for i in ref}
        jobs += [(fold, n, {i: seq[i] for i in sorted(ref)}, {i: seq[i] for i in q[n:n+40]}, meta) for n in range(0, len(q), 40)]
    calls = []
    with ProcessPoolExecutor(10) as p:
        for block in p.map(whole, jobs):
            for fold, q, hits in block:
                for arm, ref in refs[fold].items():
                    r = rank(q, [h for h in hits if h[2] in ref])
                    calls.append(dict(fold=fold, arm=arm, n_ref=len(ref), **r))
    fold = 'order_Ptilidiales'
    for arm, ref in refs[fold].items():
        direct = search(W/fold/arm, 'M2', {i: seq[i] for i in sorted(ref)}, {i: seq[i] for i in folds[fold][0]}, m)
        mine = {x['query']: x for x in calls if (x['fold'], x['arm']) == (fold, arm)}
        for x in direct:
            if any(x.get(k) != mine[x['query']].get(k) for k in ('family', 'best', 'score', 'second', 'second_score')):
                raise SystemExit(f'STOP: subset hits differ from a direct search: {arm} {x["query"]}')
    calls.sort(key=lambda x: (x['fold'], x['arm'], x['query']))
    for x in calls:
        x.update(group=part(m[x['query']]), truth=m[x['query']]['family'], right=int(x.get('family') == m[x['query']]['family']))
    table(OUT/'calls.tsv', 'fold group arm n_ref query truth family right code best score second second_score identity gap',
          [{k: v for k, v in x.items() if k not in ('evalue', 'clan', 'tie')} for x in calls if x['arm'] in ('full', 'public', 'completed')])

    # The whole-reference arm must repeat the official calls one by one.
    mine = {x['query']: x for x in calls if x['arm'] == 'full' and x['fold'].startswith('order_')}
    bad = []
    n = right = 0
    for fold in folds:
        if fold.startswith('order_'):
            for x in rows(Path('results/test_run/folds')/fold/'calls.tsv'):
                if x['method'] == 'M2' and x['input'] == 'full':
                    n += 1
                    right += int(x['right'])
                    y = mine[x['query']]
                    if (x['family'], x['best'], int(x['right'])) != (y['family'], y['best'], y['right']):
                        bad.append(x['query'])
    if bad or n != len(mine) or right != sum(x['right'] for x in mine.values()) or (n, right) != (2034, 1776):
        raise SystemExit(f'STOP: official M2 not reproduced: n={n} right={right} different={bad[:10]}')
    print('Official M2 reproduced: 1,776 of 2,034, every best hit the same')

    fams = {(f, a): {m[i]['family'] for i in r} for f, v in refs.items() for a, r in v.items()}
    result = []
    for scope, test in [('main', lambda x: x['fold'].startswith('order_')),
                        *((g, lambda x, g=g: x['group'] == g) for g in ('angiosperm', 'gymnosperm', 'nonseed')),
                        *((g, lambda x, g=g: m[x['query']]['taxon_group'] == g) for g in ('fern', 'lycophyte', 'liverwort'))]:
        for arm in refs['order_Pinales']:
            by = defaultdict(list)
            for x in calls:
                if test(x) and x['arm'] == arm:
                    by[x['fold']].append(x)
            pool = [x for v in by.values() for x in v]
            result.append(dict(queries=scope, reference=arm, orders=len(by), n=len(pool), right=sum(x['right'] for x in pool),
                family_in_reference=sum(x['truth'] in fams[x['fold'], arm] for x in pool),
                no_second=sum(x['code'] == 'no_second' for x in pool), no_hit=sum(x['code'] == 'no_hit' for x in pool),
                ref_min=min(x['n_ref'] for x in pool), ref_max=max(x['n_ref'] for x in pool),
                pooled=round(100*sum(x['right'] for x in pool)/len(pool), 2),
                mean_of_orders=round(100*sum(sum(x['right'] for x in v)/len(v) for v in by.values())/len(by), 2)))
    table(OUT/'accuracy.tsv', ' '.join(result[0]), result)
    print((OUT/'accuracy.tsv').read_text())
    table(OUT/'by_order.tsv', 'fold n arm ref right', [dict(fold=f, n=len(folds[f][0]), arm=a, ref=len(r),
          right=sum(x['right'] for x in calls if (x['fold'], x['arm']) == (f, a))) for f, v in refs.items() for a, r in v.items()])


if __name__ == '__main__':
    main()
