"""CYP736/CYP750 tree: choose the sequences, align them in two ways, trim, write the constraints. Reads data/, writes work/local_trees/A/.
python3 not_runnable/local_trees/prep_a.py          from the top folder
python3 not_runnable/local_trees/prep_a.py strict   strict reference only, writes work/local_trees_strict/A/
The rules were written before the trees were made; see the README of Additional file 6."""
import collections as C
import csv
import statistics as S
import subprocess as sp
import sys
from pathlib import Path

sys.path[:0] = ['methods/benchmark', 'methods']
import evaluate
import helpers
import make_splits

STRICT = sys.argv[1:] == ['strict']
W = Path('work/local_trees_strict/A' if STRICT else 'work/local_trees/A')
OG_FAMILIES, OG_MIN, OG_PER_GROUP = 6, 3, 3


def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter='\t'))


rec = {r['id']: r for r in rows('data/named_records/records.tsv')}
eligible = {r['id'] for r in rows('data/named_records/eligibility.tsv') if r['eligible'] == '1'}
if STRICT:
    m = make_splits.read_meta()  # with the corrected Azolla name, the strict reference of the test run
    eligible = make_splits.clean({i for i in m if m[i]['eligible'] == '1'}, m)
    assert len(eligible) == 4603


def group(i):
    r = rec[i]
    if r['family'] == 'CYP750':
        return '750'
    if r['family'] != 'CYP736':
        return 'outgroup'
    return '736Q' if r['subfamily'] == 'CYP736Q' else '736_gym' if r['taxon_group'] == 'gymnosperm' else '736_ang'


def main():
    W.mkdir(parents=True)
    seq = helpers.read_fa('data/named_records/sequences.fa')
    ing, seen = [], set()
    for i in sorted(eligible):
        if rec[i]['family'] in ('CYP736', 'CYP750') and rec[i]['sha256'] not in seen:
            seen.add(rec[i]['sha256'])
            ing.append(i)
    pool = [i for i in sorted(eligible) if rec[i]['clan'] == '71' and rec[i]['family'] not in ('CYP736', 'CYP750')]
    helpers.write_fa({i: seq[i] for i in ing}, W/'ing.fa')
    helpers.write_fa({i: seq[i] for i in pool}, W/'pool.fa')
    sp.run(['makeblastdb', '-in', 'pool.fa', '-dbtype', 'prot', '-out', 'pool'], cwd=W, check=True, capture_output=True)
    out = sp.run(['blastp', '-query', 'ing.fa', '-db', 'pool', '-max_hsps', '1', '-max_target_seqs', str(len(pool)),
                  '-num_threads', '8', '-outfmt', '6 qseqid sseqid bitscore'], cwd=W, check=True, capture_output=True, text=True).stdout
    bits = {}
    for line in out.splitlines():
        q, s, b = line.split('\t')
        bits[q, s] = float(b)
    fam = C.defaultdict(list)
    for i in pool:
        fam[rec[i]['family']].append(i)
    near = {f: S.median(max(bits.get((q, s), 0) for s in m) for q in ing) for f, m in fam.items() if len(m) >= OG_MIN}
    chosen = sorted(near, key=lambda f: (-near[f], f))[:OG_FAMILIES]
    og = []
    for f in chosen:
        by = C.defaultdict(list)
        for s in fam[f]:
            by[rec[s]['taxon_group']].append(s)
        for m in by.values():
            og += sorted(m, key=lambda s: (-S.mean(bits.get((q, s), 0) for q in ing), s))[:OG_PER_GROUP]
    ids = ing + og
    with open(W/'taxa.tsv', 'w') as f:
        f.write('id\tgroup\tfamily\tsubfamily\tname\tspecies\ttaxon_group\n')
        for i in ids:
            r = rec[i]
            f.write('\t'.join((i, group(i), r['family'], r['subfamily'], r['name'], r['species'], r['taxon_group'])) + '\n')
    with open(W/'outgroup_families.tsv', 'w') as f:
        f.write('family\tmedian_best_bits\tn_ref\tn_used\n')
        for x in chosen:
            f.write(f'{x}\t{near[x]}\t{len(fam[x])}\t{sum(rec[i]["family"] == x for i in og)}\n')
    helpers.write_fa({i: seq[i] for i in ids}, W/'all.fa')

    # S1: L-INS-i, drop columns with >= 90 % gaps (project convention). S2: PF00067 match columns, drop >= 50 % gaps.
    with open(W/'S1.aligned.fa', 'w') as f:
        sp.run(['mafft', '--localpair', '--maxiterate', '1000', '--thread', '8', '--threadit', '0', '--quiet', 'all.fa'], cwd=W, check=True, stdout=f)
    helpers.trim(W/'S1.aligned.fa', W/'S1.fa', W/'S1.cols')
    sp.run(['hmmalign', '--amino', '--outformat', 'afa', '-o', 'S2.aligned.fa', '../../../data/raw/PF00067.hmm', 'all.fa'], cwd=W, check=True)
    m = evaluate.match_cols(W/'S2.aligned.fa')
    keep = [k for k in range(len(m[ids[0]])) if sum(m[i][k] == '-' for i in ids)/len(ids) < .5]
    helpers.write_fa({i: ''.join(m[i][k] for k in keep) for i in ids}, W/'S2.fa')
    for s in ('S1', 'S2'):
        a = helpers.read_fa(W/f'{s}.fa')
        assert list(a) == ids and len({len(x) for x in a.values()}) == 1
        print(s, len(a), 'x', len(a[ids[0]]), 'most gappy', max((round(x.count('-')/len(x), 2), i) for i, x in a.items()))

    g = {i: group(i) for i in ids}
    clades = {'H1': {'736Q', '750'}, 'H2': {'736Q', '736_gym'}, 'H2b': {'736Q', '736_gym', '736_ang'}, 'H3': {'750', '736_gym', '736_ang'}}
    for h, c in clades.items():
        a, b = [i for i in ids if g[i] in c], [i for i in ids if g[i] not in c]
        (W/f'{h}.constraint').write_text(f"(({','.join(a)}),{','.join(b)});\n")
    print(C.Counter(g.values()), {f: near[f] for f in chosen}, {f: sum(rec[i]['family'] == f for i in og) for f in chosen})


if __name__ == '__main__':
    main()
