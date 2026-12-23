"""Fig. 3: comparison of methods. Also writes table_resources.tsv, run time and memory."""
from collections import Counter

from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import Patch

from figlib import (COL, FOLDS, GRID, INK, MARK, MM, MUTED, NAME, ORDERS, OUTCOME, ROOT, WIDTH, S, acc, axmm, calls, expect, legendmm, main_calls, numbering, plt, save, textmm, tsv)

D = [r for r in main_calls() if r['known'] == '1']
M = ('M2', 'M3', 'M4')
SHORT = [f[6:] for f in ORDERS]
K = len(ORDERS)
YS = [*range(K), K+.4, K+1.4]
fig = plt.figure(figsize=(WIDTH, 184*MM))
TOP, HIGH, LOW = 14, 74, 116  # upper row: top and height; lower row: top (mm)
for t, x, y in (('a', 2, 10), ('b', 82, 10), ('c', 126, 10), ('d', 2, LOW-11)):
    textmm(fig, x, y, t, fontsize=9, fontweight='bold')


def rowaxis(a, labels):
    a.set(ylim=(K+1.9, -.6), yticks=YS)
    a.set_yticklabels([*labels, 'Mean of orders', 'All queries pooled'] if labels else [])
    a.axhline(K-.4, color=MUTED, lw=.6)
    a.grid(axis='x', color=GRID, lw=.5)
    a.tick_params(axis='y', length=0)


# a  per order
A = {m: acc([r for r in D if r['method'] == m]) for m in M}
n = {f: A['M2'][0][f][1] for f in ORDERS}
a = axmm(fig, 34, TOP, 44, HIGH)
out = []
for m, off in zip(M, (-.3, 0, .3)):
    d, macro, micro = A[m]
    v = [d[f][0]/d[f][1] for f in ORDERS]+[macro, micro]
    a.plot([100*x for x in v], [y+off for y in YS], MARK[m], color=COL[m], ms=4.2, mec='white', mew=.4, ls='', label=NAME[m], clip_on=False, zorder=3)
    out += [(m, s, *d[f], d[f][0]/d[f][1]) for s, f in zip(SHORT, ORDERS)]+[(m, 'macro', '', K, macro), (m, 'micro', sum(h for h, _ in d.values()), sum(n.values()), micro)]
rowaxis(a, [f'{s} ({n[f]})' for s, f in zip(SHORT, ORDERS)])
a.set(xlim=(35, 101.5), xlabel='Family correct, known families (%)')
legendmm(fig, 14, 4, *a.get_legend_handles_labels(), ncol=3, handletextpad=.2)
tsv('fig3a', 'method order hits n accuracy', out)
for m, macro, micro in (('M2', 94.3, 93.3), ('M3', 92.1, 94.7), ('M4', 88.7, 92.3)):
    expect(f'{m} known macro', 100*A[m][1], macro)
    expect(f'{m} known micro', 100*A[m][2], micro)

# b  difference per order; the interval is read from bootstrap.tsv (the prespecified result)
b = axmm(fig, 86, TOP, 37, HIGH)
boot = {r['method']: r for r in numbering.table(ROOT/'results/test_run/bootstrap.tsv') if r['metric'] == 'known'}
out = []
for m, off in (('M3', -.17), ('M4', .17)):
    dif = [100*(A[m][0][f][0]-A['M2'][0][f][0])/n[f] for f in ORDERS]
    b.plot(dif, [y+off for y in range(K)], MARK[m], color=COL[m], ms=4.2, mec='white', mew=.4, ls='', zorder=3)
    mean, lo, hi = (100*float(boot[m][k]) for k in ('delta', 'lo', 'hi'))
    expect(f'{m}-M2 macro', S.mean(dif), mean, 1e-6)
    b.plot([lo, hi], [K+.4+off*1.6]*2, color=COL[m], lw=1.8, solid_capstyle='butt')
    b.plot(mean, K+.4+off*1.6, MARK[m], color=COL[m], ms=5, mec='white', mew=.4, zorder=3)
    mi = 100*(A[m][2]-A['M2'][2])
    b.plot(mi, K+1.4+off, MARK[m], color=COL[m], ms=4.2, mec='white', mew=.4, zorder=3)
    out += [(m, s, x, '', '', n[f]) for s, f, x in zip(SHORT, ORDERS, dif)]+[(m, 'macro', mean, lo, hi, K), (m, 'micro', mi, '', '', sum(n.values()))]
rowaxis(b, None)
b.axvline(0, color=INK, lw=.7)
b.set(xlim=(-30, 12), xticks=range(-30, 11, 10), xlabel='Difference from M2 (points)')
tsv('fig3b', 'method order difference_points ci_lo ci_hi n', out)

# c  wrong calls and abstentions; orange and green are M3 and M4 here, so wrong calls take the colour of the method
c = axmm(fig, 133, TOP, 34, HIGH)
out, x0 = [], 0
lab = []
for title, how in (('Mean of orders', 'macro'), ('Pooled', 'micro')):
    for m in M:
        per = {f: Counter(r['state'] for r in D if r['method'] == m and r['fold'] == f) for f in ORDERS}
        tot = sum(per.values(), Counter())
        left = 0
        for s in ('wrong', 'abstained'):
            v = 100*(S.mean(per[f][s]/n[f] for f in ORDERS) if how == 'macro' else tot[s]/sum(n.values()))
            c.barh(x0, v, left=left, height=.7, color=COL[m] if s == 'wrong' else OUTCOME[s], edgecolor='white', lw=.4)
            left += v
            out.append((how, m, s, tot[s], sum(n.values()), v/100))
        c.text(left+.3, x0, f'{tot["wrong"]} + {tot["abstained"]}' if how == 'micro' else f'{left:.1f}%', va='center', color=MUTED)
        lab.append((x0, m))
        x0 += 1
    x0 += .8
    if how == 'micro':
        assert (tot['wrong'], tot['abstained']) == (86, 60)
c.set(ylim=(x0-.5, -1.2), xlim=(0, 15), yticks=[y for y, _ in lab], xlabel='Known-family queries lost (%)')
c.set_yticklabels([m for _, m in lab])
c.tick_params(axis='y', length=0)
c.text(0, -.6, ' Mean of orders', color=INK, va='bottom')
c.text(0, 3.2, ' Pooled (n wrong + abstained)', color=INK, va='bottom')
legendmm(fig, 133, 5.8, [tuple(Patch(color=COL[m]) for m in M), Patch(color=OUTCOME['abstained'])], ['Wrong family', 'Abstained'], handler_map={tuple: HandlerTuple(None, pad=.2)}, handlelength=2, labelspacing=.5)
tsv('fig3c', 'averaging method outcome n_pooled n_total share', out)

# d  fragments of the genome-wide species
SP = (('gold_marchantia', 'Marchantia (A)'), ('gold_wheat', 'Wheat (B)'), ('gold_maize', 'Maize (B)'))
INP = ('full', 'start', 'mid', 'end')
out = []
for j, (sp, name) in enumerate(SP):
    ax = axmm(fig, 14+52.5*j, LOW, 48, 54)
    for suffix, fill in (('', True), ('_order', False)):
        if not (FOLDS/(sp+suffix)).exists():
            continue
        R = [r for r in calls(sp+suffix) if r['known'] == '1']
        for m, off in zip(M, (-.3, 0, .3)):
            v = []
            for i in INP:
                x = [r['ok'] for r in R if r['method'] == m and r['input'] == i]
                v.append(100*S.mean(x))
                out.append((name, 'same order removed' if suffix else 'species removed', m, i, sum(x), len(x), S.mean(x)))
            ax.plot([k+off+(-.07 if fill else .07) for k in range(4)], v, MARK[m], color=COL[m], mfc=COL[m] if fill else 'white', mec='white' if fill else COL[m], mew=.4 if fill else 1,
                    ms=4.6 if fill else 3.8, ls='', clip_on=False, zorder=3 if fill else 2)
    ax.set(ylim=(45, 101), xlim=(-.5, 3.5), xticks=range(4), title=name)
    ax.set_xticklabels(['Full', 'Start', 'Middle', 'End'])
    ax.grid(axis='y', color=GRID, lw=.5)
    if j:
        ax.set_yticklabels([])
    else:
        ax.set_ylabel('Family correct, known families (%)')
h = [tuple(plt.Line2D([], [], marker=MARK[m], ls='', color=MUTED, mfc=fc, ms=3.8) for m in M) for fc in (MUTED, 'white')]
legendmm(fig, 14, LOW-11, h, ['Filled: only the query species removed from reference', 'Open: its whole order removed'], ncol=2, handler_map={tuple: HandlerTuple(None, pad=.3)}, handlelength=3)
textmm(fig, 90.5, LOW+62, 'Full length, or 110-aa fragments from the start, middle or end of the P450 domain', ha='center')
got = {(x[0][:4], x[1][:4], x[3], x[2]): (x[4], x[5]) for x in out}
assert [got['Marc', 'spec', 'start', m] for m in M] == [(94, 111), (101, 111), (102, 111)]
assert [got['Marc', 'same', 'end', m] for m in M] == [(60, 101), (50, 101), (74, 101)]
tsv('fig3d', 'species reference method input hits n accuracy', out)

# run time and memory
use = [r for f in ORDERS for r in numbering.table(FOLDS/f/'usage.tsv') if r['method'] in ('M1', 'M2', 'M3', 'M4')]
tab = []
for m in ('M1', 'M2', 'M3', 'M4'):
    t = [float(r['seconds']) for r in use if r['method'] == m]
    mem = [float(r['peak_MiB']) for r in use if r['method'] == m]
    tab.append((m, 'Linux workstation (5090), up to 16 CPU threads' if m == 'M4' else 'Mac, search with 1 thread, methods run side by side', len(t), sum(t), S.median(t), min(t), max(t), max(mem),
                'NOT comparable across machines; M4 time excludes the M2 search it depends on'))
tsv('table_resources', 'method machine folds total_s median_s min_s max_s peak_MiB_single_process note', tab)
save(fig, 'fig3')
