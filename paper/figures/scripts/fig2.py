"""Fig. 2: is the family represented in the reference."""
from collections import defaultdict

from figlib import (COL, FOLDS, GRID, LINK, MARK, MM, MUTED, NAME, ORDERS, OUTCOME, ROOT, WIDTH, S, acc, axmm, expect, legendmm, main_calls, meta, plt, rows, save, textmm, tsv)
from make_splits import read_meta

rec = meta()
D = main_calls()
SHORT = [f[6:] for f in ORDERS]
Y = list(range(len(ORDERS)))
fig = plt.figure(figsize=(WIDTH, 157*MM))
X, W, H = (36, 81.5, 127), 40, 54  # left edges of the three columns, panel width and height (mm); all five panels share width and scale
TOP, LOW = 14, 93
ax = {(i, j): axmm(fig, X[j], y, W, H) for i, y, js in ((0, TOP, (0, 1, 2)), (1, LOW, (0, 2))) for j in js}
for t, x, y in (('a', 2, 4), ('b', 122, 4), ('c', 2, LOW-10), ('d', 86, LOW-10)):
    textmm(fig, x, y, t, fontsize=9, fontweight='bold')


def rowaxis(a, labels, show=True):
    k = len(ORDERS)
    a.set(ylim=(k+1.9, -.6), yticks=[*Y, k+.4, k+1.4], xlim=(0, 103), xticks=range(0, 101, 25))
    a.set_yticklabels([*labels, 'Mean of orders', 'All queries pooled'] if show else [])
    a.axhline(k-.4, color=MUTED, lw=.6)
    a.grid(axis='x', color=GRID, lw=.5)
    a.tick_params(axis='y', length=0)


def above(a, s, side='right'):
    """Grey text above the panel, level with the title; right: on the side of the row names."""
    a.annotate(s, (0, 1), (-3.5 if side == 'right' else 0, 6), xycoords='axes fraction', textcoords='offset points', ha=side, color=MUTED)


def dots(a, res, m, off=0):
    d, macro, micro = res
    a.plot([100*d[f][0]/d[f][1] for f in ORDERS]+[100*macro, 100*micro], [y+off for y in Y]+[len(Y)+.4+off, len(Y)+1.4+off],
           MARK[m], color=COL[m], ms=4.6, mec='white', mew=.5, label=NAME[m], ls='', clip_on=False, zorder=3)


# a  accuracy per order
out = []
known = [r for r in D if r['known'] == '1']
for j, (name, pool) in enumerate((('Family present in reference', known), ('End to end, all queries', D))):
    a = ax[0, j]
    nn = {}
    for m in ('M1', 'M2'):
        res = acc([r for r in pool if r['method'] == m])
        dots(a, res, m)
        nn = {f: n for f, (_, n) in res[0].items()}
        out += [(name, m, f[6:], h, n, h/n) for f, (h, n) in res[0].items()]
        out += [(name, m, 'macro', '', len(ORDERS), res[1]), (name, m, 'micro', sum(h for h, _ in res[0].values()), sum(nn.values()), res[2])]
        if m == 'M1':
            base = res
        else:
            for y, v, w in [(y, base[0][f], res[0][f]) for y, f in enumerate(ORDERS)]:
                a.plot([100*v[0]/v[1], 100*w[0]/w[1]], [y, y], color=LINK, lw=1.2, zorder=1)
    a.set(title=name, xlabel='Family assigned correctly (%)')
    if j == 0:
        n_known = nn
    rowaxis(a, [f'{s} ({n_known[f]}/{sum(r["fold"] == f and r["method"] == "M2" for r in D)})' for s, f in zip(SHORT, ORDERS)], j == 0)
above(ax[0, 0], 'Order (n known/all)')
legendmm(fig, X[0], 4, *ax[0, 0].get_legend_handles_labels(), ncol=2, handletextpad=.2)
v = {(x[0][:3], x[1], x[2]): x[5] for x in out}
expect('M2-M1 end to end macro', 100*(v['End', 'M2', 'macro']-v['End', 'M1', 'macro']), 45.5)
expect('M2 known macro', 100*v['Fam', 'M2', 'macro'], 94.3)
expect('M2 known micro', 100*v['Fam', 'M2', 'micro'], 93.3)
tsv('fig2a', 'query_set method order hits n accuracy', out)

# b  reasons for the losses. For M1, absent means that Arabidopsis has no sequence of the family
b = ax[0, 2]
out, tot = [], {}
for m, off in (('M1', -.2), ('M2', .2)):
    per = []
    for f in ORDERS:
        x = [r for r in D if r['fold'] == f and r['method'] == m]
        absent = sum(r['own_known'] == '0' for r in x)
        wrong = sum(r['own_known'] == '1' and not r['ok'] for r in x)
        assert not any(r['ok'] and r['own_known'] == '0' for r in x)
        per.append((absent, wrong, len(x)))
        out.append((m, f[6:], len(x), len(x)-absent-wrong, absent, wrong))
    A, W, N = map(sum, zip(*per))
    tot[m] = A, W
    fr = [(a/n, w/n) for a, w, n in per]+[(S.mean(a/n for a, _, n in per), S.mean(w/n for _, w, n in per)), (A/N, W/N)]
    out += [(m, 'macro_share', len(ORDERS), 1-sum(fr[-2]), *fr[-2]), (m, 'pooled', N, N-A-W, A, W)]
    ys = [y+off for y in [*Y, len(Y)+.4, len(Y)+1.4]]
    b.barh(ys, [100*a for a, _ in fr], height=.36, color=OUTCOME['family absent'], edgecolor='white', lw=.4, label='Family absent from reference' if m == 'M1' else None)
    b.barh(ys, [100*w for _, w in fr], left=[100*a for a, _ in fr], height=.36, color=OUTCOME['wrong'], edgecolor='white', lw=.4, label='Family present, called wrongly' if m == 'M1' else None)
rowaxis(b, SHORT, False)
b.set(xlabel='Queries lost (%)')
legendmm(fig, X[2], 4, *b.get_legend_handles_labels(), handlelength=1, labelspacing=.5)
above(b, 'Upper bar M1, lower bar M2', 'left')
expect('M2 absent', tot['M2'][0], 130, 0)
expect('M2 wrong', tot['M2'][1], 128, 0)
expect('M1 family in Arabidopsis', 2034-tot['M1'][0], 969, 0)
expect('M1 wrong although present', tot['M1'][1], 969-913, 0)
tsv('fig2b', 'method order n correct family_absent wrong', out)

# c  coverage control
c = ax[1, 0]
ctl = {f: rows(ROOT/f'results/test_run/controls/coverage_{f}.tsv') for f in ORDERS}
full = {f: S.mean(int(r['full']) for r in x) for f, x in ctl.items()}
one = {f: S.mean(int(r['right']) for r in x) for f, x in ctl.items()}
nq = {f: len(x)//20 for f, x in ctl.items()}
T = sum(nq.values())
fv = [full[f] for f in ORDERS]+[S.mean(full.values()), sum(full[f]*nq[f] for f in ORDERS)/T]
ov = [one[f] for f in ORDERS]+[S.mean(one.values()), sum(one[f]*nq[f] for f in ORDERS)/T]
ys = [*Y, len(Y)+.4, len(Y)+1.4]
for y, p, q in zip(ys, fv, ov):
    c.plot([100*p, 100*q], [y, y], color=LINK, lw=1.2, zorder=1)
c.plot([100*x for x in fv], ys, 'o', color=COL['M2'], ms=4.6, mec='white', mew=.5, label='All species kept', clip_on=False, zorder=3)
c.plot([100*x for x in ov], ys, 'o', mfc='white', mec=COL['M2'], ms=4.2, mew=1, label='True family kept in one species', clip_on=False, zorder=3)
c.set(xlabel='M2 correct (%)')
rowaxis(c, [f'{s} ({nq[f]})' for s, f in zip(SHORT, ORDERS)])
legendmm(fig, X[0], LOW-10, *c.get_legend_handles_labels(), handletextpad=.2, labelspacing=.5)
expect('coverage loss macro', 100*(fv[-2]-ov[-2]), 28.7)
tsv('fig2c', 'order n_queries accuracy_all_species accuracy_one_species', [(s, n, p, q) for s, n, p, q in zip(SHORT+['macro', 'micro'], [nq[f] for f in ORDERS]+[len(ORDERS), T], fv, ov)])

# d  does the kept species have the subfamily of the query
taxid = {i: r['taxid'] for i, r in read_meta().items()}  # read as for the splits, with the corrected Azolla name
by = defaultdict(list)
for i, r in rec.items():
    by[taxid[i], r['family']].append(i)
keep = {(r['fold'], r['draw'], q): r['keep_taxid'] for r in rows(ROOT/'data/splits/coverage.tsv') for q in r['query_ids'].split(',')}
cnt = defaultdict(lambda: [0, 0])
for f in ORDERS:
    ref = set((ROOT/f'data/splits/{f}.ref.ids').read_text().split())
    for r in ctl[f]:
        q = rec[r['query']]
        same = any(rec[i]['subfamily'] == q['subfamily'] for i in by[keep[f, r['draw'], r['query']], q['family']] if i in ref)
        for key in (f, 'micro'):
            cnt[key, same][0] += int(r['right'])
            cnt[key, same][1] += 1
d = ax[1, 2]
out = []
for same, style, lab in ((True, dict(marker='o', color=COL['M2'], mec='white', mew=.5, ms=4.6), 'Same subfamily kept'),
                         (False, dict(marker='o', mfc='white', mec=COL['M2'], mew=1, ms=4.2), 'Only other subfamilies kept')):
    fr = {f: cnt[f, same][0]/cnt[f, same][1] for f in ORDERS if cnt[f, same][1]}
    h, n = cnt['micro', same]
    vals = [fr.get(f) for f in ORDERS]+[S.mean(fr.values()), h/n]
    d.plot([100*x for x in vals if x is not None], [y for y, x in zip(ys, vals) if x is not None], ls='', label=lab, clip_on=False, zorder=3, **style)
    out += [(lab, f[6:], *cnt[f, same], fr.get(f, '')) for f in ORDERS]+[(lab, 'macro', '', len(fr), vals[-2]), (lab, 'micro', h, n, h/n)]
    expect(f'coverage split same={same}', 100*h/n, 97.2 if same else 46.0)
rowaxis(d, [f'{s} ({cnt[f, True][1]}/{cnt[f, False][1]})' for s, f in zip(SHORT, ORDERS)])
above(d, 'Order (n draws same/other)')
above(c, 'Order (n queries)')
d.set(xlabel='M2 correct with one species (%)')
legendmm(fig, X[2], LOW-10, *d.get_legend_handles_labels(), handletextpad=.2, labelspacing=.5)
tsv('fig2d', 'kept_species order hits query_draws accuracy', out)
save(fig, 'fig2')
