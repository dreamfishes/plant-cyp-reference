"""Read the local trees: A, CYP736/CYP750; B, CYP86. The rules are in the README of Additional file 6.
python3 not_runnable/local_trees/analyse.py > results/local_trees/analysis.txt            from the top folder; add test for a self-check
python3 not_runnable/local_trees/analyse.py strict > results/local_trees/analysis_strict.txt   only the tree from the strict reference:
                                                      reads work/local_trees_strict/A, writes results/local_trees/A_strict_*"""
import collections as C
import csv
import json
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, 'methods')
import evaluate
import numbering

A, B, OUT = Path('work/local_trees/A'), Path('work/local_trees/B'), Path('results/local_trees')
P = 'A'   # prefix of the output files
UFB, ALRT = 95, 80


def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def splits(newick, out):
    """[(side without outgroup, SH-aLRT, UFBoot)]; branches with outgroup on both sides are skipped."""
    nodes, top = evaluate.parse_newick(newick)
    below = evaluate.leaf_sets(nodes, top)
    res = []
    for k, side in below.items():
        if k == top or not nodes[k]['children']:
            continue
        s = evaluate.ingroup_side(side, below[top], out)
        if s and nodes[k]['label']:
            a, u = map(float, nodes[k]['label'].split('/'))
            res.append((s, a, u))
    return res, below[top]


def good(x):
    return x[1] >= ALRT and x[2] >= UFB


def judge_a(sp, g):
    """Row of the table of rules, and the branches it rests on."""
    of = lambda *k: frozenset(i for i in g if g[i] in k)
    q, n750, gym, ang = of('736Q'), of('750'), of('736_gym'), of('736_ang')
    hit = {1: [x for x in sp if good(x) and x[0] == q | n750],
           2: [x for x in sp if good(x) and q <= x[0] and x[0] & gym and not x[0] & n750],
           3: [x for x in sp if good(x) and x[0] == n750 | gym | ang]}
    row = next((r for r in hit if hit[r]), 4)
    p736 = q | gym | ang
    nest = [x for x in sp if good(x) and n750 <= x[0] and x[0] & p736 and not p736 <= x[0]]
    nest_no_q = [x for x in nest if x[0] & (gym | ang)]
    return row, hit.get(row, []), nest, nest_no_q


def compo(s, g):
    return dict(C.Counter(sorted(g[i] for i in s)).most_common())


def au(path, names):
    t = path.read_text().split('USER TREES')[1]
    res = {}
    head = next(l for l in t.splitlines() if l.startswith('Tree') and 'logL' in l).split()
    for line in t.splitlines():
        m = re.match(r'\s*(\d+)\s+(-\d.*)', line)
        if m:
            v = [x for x in m[2].split() if x not in '+-']
            res[names[int(m[1])-1]] = dict(zip(head[1:], map(float, v)))
        elif re.match(r'\s*\d+\s+=', line) or 'identical' in line.lower():
            print('   note', line.strip())
    return res


def part_a():
    tax = rows(A/'taxa.tsv')
    g = {r['id']: r['group'] for r in tax}
    sub = {r['id']: r['subfamily'] for r in tax}
    out = {i for i in g if g[i] == 'outgroup'}
    got, tab = {}, []
    for s in ('S1', 'S2'):
        sp, leaves = splits((A/f'{s}.ml.treefile').read_text(), out)
        assert leaves == set(g)
        model = re.search(r'Best-fit model according to BIC: (\S+)', (A/f'{s}.ml.iqtree').read_text())[1]
        row, why, nest, nq = judge_a(sp, g)
        got[s] = row, bool(nest), bool(nq)
        print(f'== {s} model {model}; row {row}')
        for x in why:
            print('   basis', compo(x[0], g), f'SH-aLRT {x[1]} UFBoot {x[2]}')
        print('   nested: supported splits with all 750 and only part of 736:', [(compo(x[0], g), x[1], x[2]) for x in sorted(nest, key=lambda x: len(x[0]))][:6], '| holding a non-Q 736:', bool(nq))
        for name, ks in (('736Q', {'736Q'}), ('750', {'750'}), ('Q+750', {'736Q', '750'}), ('Q+736 all', {'736Q', '736_gym', '736_ang'}),
                         ('Q+736 gym', {'736Q', '736_gym'}), ('736 gym+ang', {'736_gym', '736_ang'}), ('750+other736', {'750', '736_gym', '736_ang'}), ('ingroup', {'736Q', '750', '736_gym', '736_ang'})):
            want = frozenset(i for i in g if g[i] in ks)
            exact = [x for x in sp if x[0] == want]
            small = min((x for x in sp if want <= x[0]), key=lambda x: len(x[0]), default=None)
            print(f'   {name}: n={len(want)}', f'clade SH-aLRT {exact[0][1]} UFBoot {exact[0][2]}' if exact else 'not a clade; smallest clade holding all '+(str((compo(small[0], g), small[1], small[2])) if small else 'none'))
        qs = frozenset(i for i in g if g[i] == '736Q')
        print('   clades around 736Q, outwards:')
        for x in sorted((x for x in sp if qs <= x[0]), key=lambda x: len(x[0]))[:12]:
            print('     ', compo(x[0], g), x[1], x[2], 'supported' if good(x) else '-', dict(C.Counter(sorted(sub[i] for i in x[0])).most_common(8)))
        for tag, plan, names in (('au', 'pre-specified', 'ML H1 H2 H2b H3'), ('aus', 'post hoc, CYP736F/G free', 'ML H1 H2s H2bs H3s')):
          for h, v in au(A/f'{s}.{tag}.iqtree', names.split()).items():
            print('   AU', plan, h, v)
            tab.append((s, model, plan, h, v['logL'], v['deltaL'], v['p-AU'], v.get('p-SH', ''), int(v['p-AU'] < .05)))
    print('FINAL row', got['S1'][0] if got['S1'][0] == got['S2'][0] else 4, 'per scheme', got)
    with open(OUT/f'{P}_topology_tests.tsv', 'w') as f:
        f.write('scheme\tmodel\tset\ttopology\tlogL\tdeltaL\tp_AU\tp_SH\trejected\n')
        f.writelines('\t'.join(map(str, r))+'\n' for r in tab)


def classify(side, ing, f86, sp):
    """side: the side without outgroup of the branch that led to the abstention in the fast tree."""
    if side == ing:
        return 'unresolved', 'root branch: outside the whole clan, not caused by CYP86 non-monophyly', None
    x = side-f86
    for s in sp:
        if good(s) and x <= s[0] and s[0] & f86 and not f86 <= s[0]:
            return 'true paraphyly', 'supported branch holds the intruders and part of CYP86', min((t for t in sp if good(t) and x <= t[0] and t[0] & f86 and not f86 <= t[0]), key=lambda t: len(t[0]))
    for s in sp:
        if good(s) and f86 <= s[0] and not s[0] & x:
            return 'fast-tree error', 'supported branch separates all CYP86 from the intruders', s
    return 'unresolved', 'no supported branch either way', None


def part_b():
    rec = {r['id']: r for r in rows('data/named_records/records.tsv')}
    tab, n, state = [], C.Counter(), []
    for o in ('Ginkgoales', 'Pinales', 'Salviniales', 'Marchantiales'):
        d = B/f'order_{o}'
        j = json.loads((d/'86/full/epa_result.jplace').read_text())
        nodes, top = evaluate.parse_newick(j['tree'])
        below = evaluate.leaf_sets(nodes, top)
        leaves = below[top]
        fam = {i: rec[i]['family'] for i in leaves}
        out = {i for i in leaves if rec[i]['clan'] != '86'}
        ing = leaves-out
        f86 = frozenset(i for i in ing if fam[i] == 'CYP86')
        sp, l2 = splits((d/'full86.treefile').read_text(), out)
        assert l2 == leaves
        fast = [(evaluate.ingroup_side(b, leaves, out), 100, 100) for k, b in below.items() if k != top]
        for tag, ss in (('fast', [x for x in fast if x[0]]), ('full', sp)):
            m = min((x for x in ss if f86 <= x[0]), key=lambda x: len(x[0]), default=(ing, '', ''))
            mono = m[0] == f86
            state.append((o, tag, len(f86), int(mono), *(m[1:] if tag == 'full' else ('', '')), ','.join(f'{k}:{v}' for k, v in C.Counter(sorted(fam[i] for i in m[0]-f86)).most_common())))
            print('==', *state[-1])
        x951 = frozenset(i for i in ing if fam[i] == 'CYP951')
        for x in sorted((x for x in sp if x951 <= x[0]), key=lambda x: len(x[0]))[:6]:
            print('   full tree, around CYP951:', dict(C.Counter(sorted(fam[i] for i in x[0])).most_common()), x[1], x[2], 'supported' if good(x) else '-')
        edge = {node['edge']: k for k, node in enumerate(nodes)}
        place = {q if isinstance(q, str) else q[0]: p['p'] for p in j['placements'] for q in p.get('n', p.get('nm', []))}
        ei, li = j['fields'].index('edge_num'), j['fields'].index('like_weight_ratio')
        for r in numbering.table(f'results/test_run/folds/order_{o}/calls.tsv'):
            if (r['method'], r['input'], r['truth'], r['code']) != ('M4', 'full', 'CYP86', 'low_lwr'):
                continue
            mixed = []
            for p in place[r['query']]:
                s = evaluate.ingroup_side(below[edge[p[ei]]], leaves, out)
                if s is None or len({fam[i] for i in s}) > 1:
                    mixed.append((p[li], s))
            w, s = max(mixed, key=lambda t: t[0])
            assert abs(sum(t[0] for t in mixed)-float(r['unlabelled'])) < 1e-3, r['query']
            c, why, b = classify(s, ing, f86, sp)
            n[c, why] += 1
            tab.append((o, r['query'], rec[r['query']]['name'], r['unlabelled'], f'{w:.4f}', ','.join(f'{k}:{v}' for k, v in C.Counter(sorted(fam[i] for i in s)).most_common()), c, why, b[1] if b else '', b[2] if b else ''))
    assert len(tab) == 24
    print('B verdicts', dict(n))
    for name, head, data in (('B_queries', 'order query name unlabelled_lwr top_mixed_lwr families_below_branch verdict reason sh_alrt ufboot', tab),
                             ('B_monophyly', 'order tree n_CYP86 monophyletic sh_alrt ufboot other_families_inside', state)):
        with open(OUT/f'{name}.tsv', 'w') as f:
            f.write(head.replace(' ', '\t')+'\n')
            f.writelines('\t'.join(map(str, r))+'\n' for r in data)


def test():
    g = dict(q1='736Q', q2='736Q', a='750', b='750', c='736_gym', d='736_gym', e='736_ang', o='outgroup', p='outgroup')
    run = lambda t: judge_a(splits(t, {'o', 'p'})[0], g)
    assert run('((((q1,q2)99/99,(a,b)99/99)99/99,(c,d,e)99/99)99/99,(o,p)99/99);')[0] == 1
    assert run('((((q1,q2)99/99,(a,b)99/99)99/90,(c,d,e)99/99)99/99,(o,p)99/99);')[0] == 4
    r = run('((((q1,q2)99/99,(c,d)99/99)99/99,(a,b)99/99,e)99/99,(o,p)99/99);')
    assert r[0] == 2 and not r[2]
    r = run('(((q1,q2)99/99,((a,b)99/99,(c,d,e)99/99)99/99)99/99,(o,p)99/99);')
    assert r[0] == 3 and r[3]
    # same tree, other root: same result
    assert run('(o,p,(((q1,q2)99/99,(a,b)99/99)99/99,(c,d,e)99/99)99/99);')[0] == 1
    f = frozenset
    ing, c86 = f('abcxyz'), f('abc')
    assert classify(ing, ing, c86, [])[0] == 'unresolved'
    assert classify(f('ax'), ing, c86, [(f('abx'), 90, 99)])[0] == 'true paraphyly'
    assert classify(f('ax'), ing, c86, [(f('abc'), 90, 99)])[0] == 'fast-tree error'
    assert classify(f('ax'), ing, c86, [(f('abc'), 90, 80), (f('x'), 99, 99)])[0] == 'unresolved'
    print('ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['test']:
        test()
    elif sys.argv[1:] == ['strict']:
        A, P = Path('work/local_trees_strict/A'), 'A_strict'
        part_a()
        for s in ('S1', 'S2'):
            shutil.copy(A/f'{s}.ml.treefile', OUT/f'{P}_{s}.treefile')
        for n in ('taxa', 'outgroup_families'):
            shutil.copy(A/f'{n}.tsv', OUT/f'{P}_{n}.tsv')
    else:
        OUT.mkdir(exist_ok=True)
        part_a()
        part_b()
        for s in ('S1', 'S2'):
            shutil.copy(A/f'{s}.ml.treefile', OUT/f'A_{s}.treefile')
        for d in B.iterdir():
            shutil.copy(d/'full86.treefile', OUT/f'B_{d.name[6:]}_full.treefile')
        for n in ('taxa', 'outgroup_families'):
            shutil.copy(A/f'{n}.tsv', OUT/f'A_{n}.tsv')
