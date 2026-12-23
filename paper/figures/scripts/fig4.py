"""Fig. 4: where the errors are. b reads the output of not_runnable/local_trees/analyse.py."""
import subprocess
import tempfile
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path

from matplotlib.patches import Rectangle

from figlib import (BLUE, CLADE, COL, INK, MM, MUTED, ORDERS, OUT, ROOT, WIDTH, S, axmm, expect, legendmm, main_calls, meta, plt, rows, save, textmm, tint, tsv)
import evaluate
import helpers

# group names written next to the bar in b; for 736Q and angiosperm 736 the number is with the subfamily on the next line
GN = {'736Q': 'CYP736Q\n(Ginkgo)', '750': 'CYP750\n(conifers) ({})', '736_gym': 'Other CYP736,\ngymnosperm ({})', '736_ang': 'CYP736,\nangiosperm', 'outgroup': 'Outgroup\nfamilies ({})'}
OUTFAM = lambda r: r['family'] not in ('CYP736', 'CYP750')
DOUBT = lambda i, sp: i.startswith('Fang_') and sp == 'Picea glauca'   # the 124 records with an unreliable species label
M = ('M2', 'M3', 'M4')
rec = meta()
D = main_calls()
fig = plt.figure(figsize=(WIDTH, 205*MM))


for t, x, y in (('a', 2, 4), ('b', 86, 4), ('c', 2, 77), ('d', 2, 145)):
    textmm(fig, x, y, t, fontsize=9, fontweight='bold')

# a  wrong family pairs (abstentions not counted)
wrong = {m: defaultdict(Counter) for m in M}
for r in D:
    if r['method'] in M and r['state'] == 'wrong':
        wrong[r['method']][r['truth'], r['family']][r['fold']] += 1
tot = Counter()
for m in M:
    for p, c in wrong[m].items():
        tot[p] += sum(c.values())
pairs = sorted(tot, key=lambda p: (-tot[p], p))
TOP = 12
a = axmm(fig, 20, 12, 62, 51)
for m, off in zip(M, (-.27, 0, .27)):
    v = [sum(wrong[m][p].values()) for p in pairs[:TOP]]
    a.barh([y+off for y in range(TOP)], v, height=.25, color=COL[m], label=m)
for y, p in enumerate(pairs[:TOP]):
    v = [sum(wrong[m][p].values()) for m in M]
    a.text(max(v)+1.5, y, ' / '.join(map(str, v)), va='center', color=MUTED)
a.set(ylim=(TOP-.4, -.6), xlim=(0, 112), yticks=range(TOP), xlabel='Wrong calls (n)')
a.set_yticklabels([f'{t[3:]} → {c[3:]}' for t, c in pairs[:TOP]])
a.tick_params(axis='y', length=0)
legendmm(fig, 20, 4, *a.get_legend_handles_labels(), ncol=3, handlelength=1)
textmm(fig, 2, 9, 'True → called family', color=MUTED)
sums = {m: sum(sum(c.values()) for c in wrong[m].values()) for m in M}
assert sums == {'M2': 128, 'M3': 101, 'M4': 86}, sums
assert sum(wrong['M2']['CYP750', 'CYP736'].values()) == 85 and sum(wrong['M2']['CYP736', 'CYP750'].values()) == 22
nk = {m: Counter(r['fold'] for r in D if r['method'] == m and r['known'] == '1') for m in M}
rest = {m: sums[m]-sum(sum(wrong[m][p].values()) for p in pairs[:TOP]) for m in M}
tsv('fig4a', 'true_family called_family M2 M3 M4 M2_mean_order_pct M3_mean_order_pct M4_mean_order_pct',
    [(*p, *(sum(wrong[m][p].values()) for m in M), *(100*S.mean(wrong[m][p][f]/nk[m][f] for f in ORDERS) for m in M)) for p in pairs])

# b  local tree (scheme S1)
X = ROOT/'results/local_trees'
tax = {r['id']: r for r in rows(X/'A_taxa.tsv')}
g = {i: 'unreliable' if DOUBT(i, r['species']) else r['group'] for i, r in tax.items()}
assert sum(v == 'unreliable' for v in g.values()) == 6
nodes, top = evaluate.parse_newick((X/'A_S1.treefile').read_text())
import re
txt = (X/'A_S1.treefile').read_text()
adj = defaultdict(dict)   # unrooted graph: node -> {neighbour: (length, support)}


def lengths(s):
    """Branch length of every node, in the order in which parse_newick makes the nodes."""
    out, stack, cur, k, i = {}, [], 0, 0, 0
    while i < len(s):
        c = s[i]
        if c == '(':
            stack.append(cur)
            k += 1
            cur = k
            i += 1
        elif c == ',':
            k += 1
            cur = k
            i += 1
        elif c == ')':
            cur = stack.pop()
            i += 1
        elif c == ';':
            break
        else:
            m = re.match(r'[^:,(){};]*(?::([0-9.eE+-]+))?', s[i:])
            if m[1]:
                out[cur] = float(m[1])
            i += len(m[0])
    return out


L = lengths(txt)
for k, x in enumerate(nodes):
    if x['parent'] is not None:
        sup = tuple(map(float, x['label'].split('/'))) if x['children'] and x['label'] else None
        adj[k][x['parent']] = adj[x['parent']][k] = (L[k], sup)
below = evaluate.leaf_sets(nodes, top)
allv = below[top]
ing = {i for i in g if not OUTFAM(tax[i])}
# root on the branch of the largest clade that holds outgroup sequences only
cand = [(len(s), k, flip) for k in below if k != top for flip, s in ((0, below[k]), (1, allv-below[k])) if not s & ing]
size, k0, flip = max(cand)
print('root: outgroup clade of', size, 'of', sum(OUTFAM(r) for r in tax.values()))
b = axmm(fig, 88, 9, 80, 194)
pos, segs, dots, order = [0], [], [], []


def walk(node, parent, x):
    kids = [n for n in adj[node] if n != parent]
    if not kids:
        y = pos[0]
        pos[0] += 1
        order.append(node)
        return y, 1, Counter([g[nodes[node]['name']]])
    res = []
    for n in kids:
        ln, sup = adj[node][n]
        y, c, col = walk(n, node, x+ln)
        res.append((y, c, col))
        segs.append(((x, x+ln), (y, y), next(iter(col)) if len(col) == 1 else None))
        if sup and sup[0] >= 80 and sup[1] >= 95 and c >= 8 and n != p0:  # both sides of the root are one branch, marked once
            dots.append((x+ln, y))
    tot_ = sum((r[2] for r in res), Counter())
    segs.append(((x, x), (min(r[0] for r in res), max(r[0] for r in res)), next(iter(tot_)) if len(tot_) == 1 else None))
    return S.mean(r[0] for r in res), sum(r[1] for r in res), tot_


p0 = nodes[k0]['parent']
ln, sup = adj[k0][p0]
del adj[k0][p0], adj[p0][k0]
root = len(nodes)
nodes.append({'name': None})
adj[root] = {k0: (ln/2, sup), p0: (ln/2, sup)}
adj[k0][root] = adj[p0][root] = (ln/2, sup)
walk(root, None, 0)
for x, y, k in segs:
    b.plot(x, y, color=INK if k == '736Q' else MUTED, lw=1 if k == '736Q' else .55, solid_capstyle='butt')
b.plot(*zip(*dots), 'o', color=INK, ms=2.2, zorder=4, clip_on=False)
xmax = max(max(x) for x, _, _ in segs)
strip = xmax*1.03
tip = [nodes[o]['name'] for o in order]
end = {y[0]: x[1] for x, y, _ in segs if y[0] == y[1] and y[0] in range(len(tip))}   # right end of every tip branch


def shade(i):
    """Colour of the bar; 750 is split into 750A and the rest, as in c."""
    return CLADE[{'736Q': '736Q', '736_gym': 'other 736', '736_ang': 'angiosperm 736', 'outgroup': 'outgroup',
                  '750': '750A' if tax[i]['subfamily'] == 'CYP750A' else 'other 750'}[g[i]]] if g[i] != 'unreliable' else None


BAND = {'750': tint(CLADE['other 750'], .5), '736_gym': tint(CLADE['other 736'], .5)}
for k, ys in groupby(range(len(tip)), key=lambda y: g[tip[y]]):
    y0, *_, y1 = [*ys]*2
    if k in BAND:                 # 736Q has thick black branches, 750 and other gymnosperm 736 have a shaded background
        x0 = min(x[0] for x, y, k_ in segs if k_ == k and x[0] == x[1] and y0 <= y[0] <= y1)-.02   # the root node of this group, not the node shared with its sister
        b.add_patch(Rectangle((x0, y0-.5), strip-x0, y1-y0+1, fc=BAND[k], ec='none', zorder=0))
for k, ys in groupby(range(len(tip)), key=lambda y: shade(tip[y])):
    y0, *_, y1 = [*ys]*2
    if k:
        b.add_patch(Rectangle((strip, y0-.5), strip*.025, y1-y0+1, fc=k, ec=MUTED if k == CLADE['angiosperm 736'] else 'none', lw=.5))
odd = [y for y, i in enumerate(tip) if g[i] == 'unreliable']
b.plot([end[y]+strip*.014 for y in odd], odd, 'x', color=INK, ms=2.8, mew=.7)
block = []                    # one label per run of tips; these sequences neither break a run nor count
for i in tip:
    block.append(g[i] if g[i] != 'unreliable' else block[-1])
run = 0
while run < len(tip):
    end = run
    while end+1 < len(tip) and block[end+1] == block[run]:
        end += 1
    lab = Counter(tax[i]['family' if block[run] == 'outgroup' else 'subfamily'][3:] for i in tip[run:end+1] if g[i] != 'unreliable')
    if '736G' in lab:                      # three from Gnetales, outside the main outgroup clade with five CYP71
        b.text(strip*1.045, run+1, '736F, G (3)', va='center', color=MUTED)
    elif end-run >= 4:
        top4 = lab.most_common(4)
        rest_ = sum(lab.values())-sum(v for _, v in top4)
        head = GN[block[run]].format(sum(v == block[run] for v in g.values())).split('\n') if end-run > 10 else []
        body = [f'{k} ({v})' for k, v in top4]+[f'others ({rest_})']*bool(rest_)
        for t, col in ((head+['']*len(body), INK), (['']*len(head)+body, MUTED)):   # group name in black, members in grey
            b.text(strip*1.045, (run+end)/2, '\n'.join(t), va='center', linespacing=1.13, color=col)
    run = end+1
b.set(ylim=(len(order)+9, -1), xlim=(-.02, strip*1.385))
b.axis('off')
b.plot([0, .5], [len(order)+8]*2, color=INK, lw=1)
b.text(0, len(order)+7, '0.5 subst./site', ha='left', va='bottom')
legendmm(fig, 91, 4, [Rectangle((0, 0), 1, 1, fc=BLUE), plt.Line2D([], [], marker='x', ls='', color=INK, ms=2.8, mew=.7), plt.Line2D([], [], marker='o', ls='', color=INK, ms=2.2)],
         ['750A', f'Species label unreliable ({len(odd)})', 'Supported branch'], ncol=3, handlelength=1, handletextpad=.4, columnspacing=1.2)
tsv('fig4b', 'tree_order id group family subfamily name species', [(k, i, g[i], tax[i]['family'], tax[i]['subfamily'], tax[i]['name'], tax[i]['species']) for k, i in enumerate(nodes[o]['name'] for o in order)])

# c  identity to the best hit (by bit score); other 736: gymnosperms without Ginkgo
FASTA = ROOT/'data/named_records/sequences.fa'
pairs = defaultdict(list)   # (query group, target group) -> [(id, identity)]


def measure():
    el = {r['id'] for r in rows(ROOT/'data/named_records/eligibility.tsv') if r['eligible'] == '1'}
    seq = helpers.read_fa(FASTA)
    ids = [i for i in rec if i in el and not OUTFAM(rec[i]) and not DOUBT(i, rec[i]['species'])]
    with tempfile.TemporaryDirectory() as t:
        helpers.write_fa({i: seq[i] for i in ids}, Path(t)/'p.fa')
        subprocess.run(['makeblastdb', '-in', 'p.fa', '-dbtype', 'prot', '-out', 'p'], cwd=t, check=True, capture_output=True)
        hits = subprocess.run(['blastp', '-query', 'p.fa', '-db', 'p', '-max_hsps', '1', '-max_target_seqs', '5000', '-num_threads', '8',
                               '-outfmt', '6 qseqid sseqid nident length bitscore'], cwd=t, check=True, capture_output=True, text=True).stdout
    best = defaultdict(dict)
    for line in hits.splitlines():
        q, s, n, ln_, x = line.split('\t')
        best[q][s] = float(x), 100*int(n)/int(ln_)
    grp = {}
    for i in ids:
        r = rec[i]
        grp[i] = ('736Q' if r['subfamily'] == 'CYP736Q' else '750A' if r['subfamily'] == 'CYP750A' else 'other 750' if r['family'] == 'CYP750'
                  else 'other 736' if r['taxon_group'] == 'gymnosperm' and not r['species'].startswith('Ginkgo') else None)
    for q in CG:
        for t in CG:
            if t != q:
                pairs[q, t] = [(i, max(best[i].get(s, (0, 0)) for s in ids if grp[s] == t)[1]) for i in ids if grp[i] == q]


CG = ('736Q', '750A', 'other 750', 'other 736')
if FASTA.exists():
    measure()
else:   # without sequences: use the stored values
    print('no', FASTA.name, '- panel c is drawn from fig4c.tsv')
    for r in rows(OUT/'fig4c.tsv'):
        pairs[r['query_group'], r['target_group']].append((r['query'], float(r['identity_to_best_hit'])))
c = axmm(fig, 20, 81, 62, 51)
out, y, ticks, med = [], 0, [], {}
for q in CG:
    n = len(next(v for (a_, _), v in pairs.items() if a_ == q))
    c.text(33.3, y-.85, f'Query {q} (n = {n})', va='center')
    for t in CG:
        if t == q:
            continue
        v = [x for _, x in pairs[q, t]]
        med[q, t] = S.median(v)
        c.plot(v, [y+((k*7) % 11-5)*.045 for k in range(len(v))], 'o', ms=2.4, mfc=CLADE[t], mec=MUTED if t != '736Q' else 'white', mew=.25)
        c.plot([med[q, t]]*2, [y-.42, y+.42], color='white', lw=2.2, solid_capstyle='butt')
        c.plot([med[q, t]]*2, [y-.42, y+.42], color=INK, lw=1.4, solid_capstyle='butt')
        c.text(72.5, y, f'{med[q, t]:.1f}', ha='right', va='center')
        out += [(q, i, t, x) for i, x in pairs[q, t]]
        ticks.append((y, t))
        y += 1
    y += 1.1
c.set(ylim=(y-1.4, -1.4), xlim=(33, 73), yticks=[a_ for a_, _ in ticks], xlabel='Identity to best hit in target group (%)')
c.set_yticklabels([f'to {t}' for _, t in ticks])
c.tick_params(axis='y', length=0)
c.text(72.5, -1.55, 'median', ha='right', va='bottom', color=MUTED)
for (q, t), w in {('736Q', 'other 736'): 53.6, ('750A', '736Q'): 56.9, ('750A', 'other 750'): 52.9, ('other 750', '736Q'): 54.6, ('other 750', '750A'): 51.6}.items():
    expect(f'{q} -> {t}', med[q, t], w)
tsv('fig4c', 'query_group query target_group identity_to_best_hit', out)

# d  queries whose family is absent: the 12 most frequent families, the rest together
R = [r for r in D if r['method'] == 'M2' and r['known'] == '0']
assert len(R) == 130 and sum(float(r['identity']) >= 40 for r in R) == 51
cnt = Counter(r['truth'] for r in R)
topf = [f for f, _ in sorted(cnt.items(), key=lambda x: (-x[1], x[0]))[:12]]
d = axmm(fig, 20, 149, 36, 46)
lab = []
for y, f in enumerate([*topf, None]):
    x = [r for r in R if (r['truth'] == f if f else r['truth'] not in topf)]
    d.plot([float(r['identity']) for r in x], [y+((k*7) % 11-5)*.05 for k in range(len(x))], 'o', ms=3, color=COL['M2'], alpha=.6, mew=0)
    dest = Counter(r['family'] for r in x)
    lab.append(f'{f[3:]} ({len(x)})' if f else f'{len(cnt)-len(topf)} others ({len(x)})')
    d.text(1.02, y, ', '.join(f'{k[3:]} ({v})' for k, v in dest.most_common(2))+(' …' if len(dest) > 2 else '') if f else f'{len(dest)} families', transform=d.get_yaxis_transform(), va='center')
d.axvline(40, color=MUTED, lw=.7, ls=(0, (3, 2)))
d.set(ylim=(12.6, -.6), yticks=range(13), xlabel='Identity to M2 best hit (%)')
d.set_yticklabels(lab)
d.tick_params(axis='y', length=0)
d.text(1.02, 1.01, 'Called as (n)', transform=d.transAxes, va='bottom', color=MUTED)
d.text(40, -.75, '40%', ha='center', va='bottom', color=MUTED)
tsv('fig4d', 'order query true_family called_family best_hit identity gap', [(r['fold'][6:], r['query'], r['truth'], r['family'], r['best'], float(r['identity']), r['gap']) for r in R])
print('beyond top pairs', rest)
save(fig, 'fig4')
