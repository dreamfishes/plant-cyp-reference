"""Exploratory: how well the score gap of M2 sorts calls with the full reference, the public files and the completed files.

python3 methods/reference_files/gaps.py search      Marchantia against each reference, needs the sequences; writes marchantia_calls.tsv
python3 methods/reference_files/gaps.py             writes gaps.tsv from the calls; needs no sequences
Main queries: calls.tsv of compare.py (whole order removed). Marchantia: only the species removed, as in the test run.
A query is known if its family is in the reference that was used.
"""
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, 'methods/benchmark')
from common import S, ids, rows, table  # noqa: E402

OUT = Path('results/reference_files')
FOLD = 'gold_marchantia'


def subsets():
    """IDs that are not in the public files, and that are still missing after complete.py."""
    return dict(full=set(), public={x['id'] for x in rows(OUT/'open_copies.tsv') if x['status'] not in ('open_exact', 'cc_by_source')},
                completed={x['id'] for x in rows(OUT/'still_missing.tsv')})


def marchantia():
    from search import search
    from strict import strict
    recs, new = strict(), Path('data/external_test/marchantia')
    lines = (new/'sequences.fa').read_text().splitlines()
    seq = {h[1:].split()[0]: s for h, s in zip(lines[::2], lines[1::2], strict=True)}
    family = {x['id']: x['family'] for x in rows(new/'records.tsv')}
    query = {q: seq[q] for q in ids(S/f'{FOLD}.query.ids')}
    calls = []
    with tempfile.TemporaryDirectory() as d:
        refs = {arm: {i: recs[i]['seq'] for i in ids(S/f'{FOLD}.ref.ids') if i not in absent} for arm, absent in subsets().items()}
        blocks = [(arm, n) for arm in refs for n in range(0, len(query), 40)]
        with ThreadPoolExecutor(8) as pool:
            found = list(pool.map(lambda b: search(Path(d, f'{b[0]}_{b[1]}'), 'M2', refs[b[0]], dict(list(query.items())[b[1]:b[1]+40]), recs), blocks))
        for (arm, _), block in zip(blocks, found):
            for r in block:
                calls.append({k: r.get(k, '') for k in 'query family code best score second second_score identity gap'.split()}
                             | dict(fold=FOLD, arm=arm, n_ref=len(refs[arm]), truth=family[r['query']], right=int(r.get('family') == family[r['query']])))
    official = {x['query']: (x['family'], x['best'], x['right']) for x in rows(Path(f'results/test_run/folds/{FOLD}/calls.tsv')) if x['method'] == 'M2' and x['input'] == 'full'}
    if official != {x['query']: (x['family'], x['best'], str(x['right'])) for x in calls if x['arm'] == 'full'}:
        raise SystemExit('STOP: official M2 calls for Marchantia not reproduced')
    table(OUT/'marchantia_calls.tsv', 'fold arm n_ref query truth family right code best score second second_score identity gap', calls)


def main():
    family = {x['id']: x['family'] for x in rows(Path('data/named_records/records.tsv'))}
    absent = subsets()
    known = {}
    sets = defaultdict(list)
    for name, calls in (('main', rows(OUT/'calls.tsv')), ('marchantia', rows(OUT/'marchantia_calls.tsv'))):
        for x in calls:
            if name == 'marchantia' or x['fold'].startswith('order_'):
                key = x['fold'], x['arm']
                if key not in known:
                    known[key] = {family[i] for i in ids(S/f'{x["fold"]}.ref.ids') if i not in absent[x['arm']]}
                sets[name, x['arm']].append((float(x['gap'] or 0), x['right'] == '1', x['truth'] in known[key], float(x['identity'])))
    out = []
    for (name, arm), v in sorted(sets.items()):
        for part, w in (('gap>=0.2', [x for x in v if x[0] >= .2]), ('gap<0.2', [x for x in v if x[0] < .2])):
            out.append(dict(queries=name, reference=arm, part=part, n=len(w), right=sum(x[1] for x in w), known_wrong=sum(x[2] and not x[1] for x in w),
                            family_absent=sum(not x[2] for x in w), family_absent_identity_ge_40=sum(not x[2] and x[3] >= 40 for x in w)))
    table(OUT/'gaps.tsv', ' '.join(out[0]), out)
    print((OUT/'gaps.tsv').read_text())


if __name__ == '__main__':
    marchantia() if sys.argv[1:] == ['search'] else main()
