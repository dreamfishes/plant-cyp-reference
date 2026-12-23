"""Reading trees and placements, and an early scoring script: score EPA-ng placement and the two similarity baselines on one direction.

Usage: python3 methods/evaluate.py <direction_dir>
Reads (inside <direction_dir>): ref.fa query.fa frags.fa tree/ref.treefile epa_full/epa_result.jplace
  epa_frag/epa_result.jplace blast_full.tsv blast_frag.tsv hmm_ref.afa hmm_query.afa hmm_frag.afa
Writes: families.tsv (reference-tree family labels), calls.tsv (one row per query x input x method), summary.tsv.

Rules, fixed before the first run:
  * Root = the outgroup (CYP72 + CYP85 clan sequences). An edge's "ingroup side" is the side without outgroups;
    an edge is labelled family F if every reference leaf on its ingroup side is F, otherwise it is unlabelled.
  * Placement call (method 'epa'): sum LWR per family label; call F if its sum >= LWR_MIN, otherwise 'uncertain'.
    Variant 'epa_nostem' (also fixed beforehand): the stem edge of each pure-F clade is treated as unlabelled.
  * Baseline 'blast40': family of the blastp best hit if its identity >= 40 %, else uncertain (RESULTS.md item 2).
  * Baseline 'hmmid40': nearest reference by identity over PF00067 match columns (>= MIN_OVERLAP shared
    columns), call its family if identity >= 40 %, else uncertain (RESULTS.md item 3, threshold not re-fitted).
"""
import collections
import json
import re
import sys
from pathlib import Path

LWR_MIN = 0.8
ID_MIN = 40.0
MIN_OVERLAP = 50


def fam(seq_id: str) -> str:
    return re.search(r'CYP\d+', seq_id).group(0)


def read_fa(p: Path) -> dict[str, str]:
    d, n = {}, None
    for line in open(p):
        if line.startswith('>'):
            n = line[1:].split()[0]
            d[n] = []
        else:
            d[n].append(line.strip())
    return {k: ''.join(v) for k, v in d.items()}


def parse_newick(s: str):
    """Return list of nodes: dict(name, label, edge, children, parent). Handles {n} jplace edge numbers."""
    nodes, i = [], 0
    def new(parent):
        nodes.append({'name': None, 'label': None, 'edge': None, 'children': [], 'parent': parent})
        if parent is not None:
            nodes[parent]['children'].append(len(nodes) - 1)
        return len(nodes) - 1

    root = cur = new(None)
    while i < len(s):
        c = s[i]
        if c == '(':
            cur = new(cur)  # first child; cur's parent becomes internal
            i += 1
        elif c == ',':
            cur = new(nodes[cur]['parent'])
            i += 1
        elif c == ')':
            cur = nodes[cur]['parent']
            i += 1
        elif c == ';':
            break
        else:
            m = re.match(r"([^:,(){};]*)(?::([0-9.eE+-]+))?(?:\{(\d+)\})?", s[i:])
            txt = m.group(1)
            if nodes[cur]['children']:
                nodes[cur]['label'] = txt or None
            else:
                nodes[cur]['name'] = txt
            if m.group(3) is not None:
                nodes[cur]['edge'] = int(m.group(3))
            i += max(len(m.group(0)), 1)
    return nodes, root


def leaf_sets(nodes, top):
    below = {}

    def rec(k):
        n = nodes[k]
        below[k] = frozenset([n['name']]) if not n['children'] else frozenset().union(*(rec(c) for c in n['children']))
        return below[k]

    rec(top)
    return below


def ingroup_side(side: frozenset, allleaves: frozenset, outg: set):
    if side & outg:
        other = allleaves - side
        return None if other & outg else other
    return side


def label_edges(nodes, top, outg: set):
    """Map node index (= edge above it) -> (ingroup side, family or None)."""
    below = leaf_sets(nodes, top)
    allleaves = below[top]
    out = {}
    for k in below:
        if k == top:
            continue
        side = ingroup_side(below[k], allleaves, outg)
        fams = {fam(x) for x in side} if side else set()
        out[k] = (side, fams.pop() if len(fams) == 1 else None)
    return out, allleaves


def stems(lab) -> set:
    """Edges whose ingroup side is a maximal pure-family set (the stem of each pure clade)."""
    res = set()
    for k, (side, f) in lab.items():
        if f is None:
            continue
        if not any(f2 == f and side < s2 for s2, f2 in lab.values() if s2 is not None):
            res.add(k)
    return res


def epa_calls(jplace: Path, outg: set, nostem: bool):
    j = json.load(open(jplace))
    nodes, top = parse_newick(j['tree'])
    lab, _ = label_edges(nodes, top, outg)
    st = stems(lab) if nostem else set()
    edge2fam = {nodes[k]['edge']: (None if k in st else f) for k, (side, f) in lab.items()}
    ei, li = j['fields'].index('edge_num'), j['fields'].index('like_weight_ratio')
    res = {}
    for pq in j['placements']:
        acc = collections.Counter()
        for p in pq['p']:
            acc[edge2fam.get(p[ei])] += p[li]
        names = [n if isinstance(n, str) else n[0] for n in pq.get('n', pq.get('nm', []))]
        best = max((f for f in acc if f), key=lambda f: acc[f], default=None)
        call = best if best and acc[best] >= LWR_MIN else None
        detail = f"best={best}:{acc[best]:.3f} unlabelled={acc[None]:.3f}" if best else f"unlabelled={acc[None]:.3f}"
        for n in names:
            res[n] = (call, detail)
    return res


def blast_calls(tsv: Path):
    best = {}
    for line in open(tsv):
        q, s, pid, *_rest = line.rstrip('\n').split('\t')
        bits = float(_rest[-1])
        if q not in best or bits > best[q][2]:
            best[q] = (s, float(pid), bits)
    return {q: ((fam(s) if pid >= ID_MIN else None), f'{s}:{pid:.1f}') for q, (s, pid, _) in best.items()}, best


def match_cols(afa: Path) -> dict[str, str]:
    return {k: ''.join(c for c in v if c.isupper() or c == '-') for k, v in read_fa(afa).items()}


def hmm_calls(ref_afa: Path, q_afa: Path):
    ref, qs = match_cols(ref_afa), match_cols(q_afa)
    res = {}
    for q, sq in qs.items():
        best = (-1.0, None)
        for r, sr in ref.items():
            n = m = 0
            for a, b in zip(sq, sr):
                if a != '-' and b != '-':
                    n += 1
                    m += a == b
            if n >= MIN_OVERLAP and 100 * m / n > best[0]:
                best = (100 * m / n, r)
        idn, r = best
        res[q] = ((fam(r) if r and idn >= ID_MIN else None), f'{r}:{idn:.1f}')
    return res


def family_table(d: Path, refids: list[str], outg: set):
    nodes, top = parse_newick(open(d / 'tree/ref.treefile').read().strip())
    lab, allleaves = label_edges(nodes, top, outg)
    side2sup = {side: nodes[k]['label'] for k, (side, f) in lab.items() if side}
    rows = []
    byfam = collections.defaultdict(set)
    for r in refids:
        if r not in outg:
            byfam[fam(r)].add(r)
    st = stems(lab)
    for f, members in sorted(byfam.items(), key=lambda x: int(x[0][3:])):
        mono = frozenset(members) in side2sup
        nclades = sum(1 for k in st if lab[k][1] == f)
        sup = side2sup.get(frozenset(members)) if mono and len(members) > 1 else ''
        sp = ','.join(sorted({m.split('_')[0] for m in members}))
        rows.append((f, len(members), sp, 'yes' if mono else 'no', nclades, sup or ''))
    return rows


def main(d: Path) -> None:
    ref = read_fa(d / 'ref.fa')
    clan = {}
    for line in open(d.parent / 'all.tsv'):
        f = line.rstrip('\n').split('\t')
        clan[f[0]] = f[4]
    outg = {r for r in ref if clan[r] != '71'}
    reffams = {fam(r) for r in ref if r not in outg}
    ft = family_table(d, list(ref), outg)
    with open(d / 'families.tsv', 'w') as f:
        f.write('family\tn_ref\tspecies\tmonophyletic\tn_pure_clades\tUFBoot\n')
        for r in ft:
            f.write('\t'.join(map(str, r)) + '\n')
    queries = {'full': list(read_fa(d / 'query.fa')), 'frag': list(read_fa(d / 'frags.fa'))}
    _, bfull = blast_calls(d / 'blast_full.tsv')
    nearest = {q: v[1] for q, v in bfull.items()}  # full-length best-hit identity, defines the <40 % subgroup
    methods = {}
    for inp in ('full', 'frag'):
        methods[(inp, 'epa')] = epa_calls(d / f'epa_{inp}/epa_result.jplace', outg, False)
        methods[(inp, 'epa_nostem')] = epa_calls(d / f'epa_{inp}/epa_result.jplace', outg, True)
        methods[(inp, 'blast40')] = blast_calls(d / f'blast_{inp}.tsv')[0]
        methods[(inp, 'hmmid40')] = hmm_calls(d / 'hmm_ref.afa', d / f'hmm_{"query" if inp == "full" else "frag"}.afa')
    rows = []
    for (inp, meth), res in methods.items():
        for q in queries[inp]:
            parent = q.split('__')[0]
            truth = fam(q)
            call, detail = res.get(q, (None, 'no result'))
            present = truth in reffams
            if present:
                outcome = 'right' if call == truth else ('abstain' if call is None else 'wrong')
            else:
                outcome = 'right' if call is None else 'wrong'
            nid = nearest.get(parent, 0.0)
            grp = 'absent' if not present else ('present_lt40' if nid < ID_MIN else 'present_ge40')
            rows.append((q, inp, meth, truth, grp, f'{nid:.1f}', call or 'uncertain', outcome, detail))
    with open(d / 'calls.tsv', 'w') as f:
        f.write('query\tinput\tmethod\ttrue_family\tgroup\tnearest_ref_id\tcall\toutcome\tdetail\n')
        for r in rows:
            f.write('\t'.join(r) + '\n')
    cnt = collections.Counter((r[1], r[2], r[4], r[7]) for r in rows)
    with open(d / 'summary.tsv', 'w') as f:
        f.write('input\tmethod\tgroup\tn\tright\twrong\tabstain\n')
        for inp in ('full', 'frag'):
            for meth in ('epa', 'epa_nostem', 'blast40', 'hmmid40'):
                for grp in ('present_ge40', 'present_lt40', 'absent'):
                    c = [cnt[(inp, meth, grp, o)] for o in ('right', 'wrong', 'abstain')]
                    f.write(f'{inp}\t{meth}\t{grp}\t{sum(c)}\t' + '\t'.join(map(str, c)) + '\n')
    print(open(d / 'summary.tsv').read())


if __name__ == '__main__':
    main(Path(sys.argv[1]))
