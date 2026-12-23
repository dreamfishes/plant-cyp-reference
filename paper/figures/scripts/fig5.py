"""Fig. 5: how far a call can be trusted."""
from collections import defaultdict

from matplotlib.legend_handler import HandlerTuple

from figlib import (COL, GRID, INK, LINK, MARK, MM, MUTED, ORDERS, PAIR, WIDTH, S, acc, axmm, calls, expect, legendmm, main_calls, plt, save, textmm, tsv)

fig = plt.figure(figsize=(WIDTH, 184*MM))
X = (14, 53, 94, 133)  # left edges of the four parts of b (mm), in two pairs; the two parts of a line up with the pairs
A, B, C = 14, 70, 136  # tops of the three rows
for t, y in (('a', 4), ('b', B-16), ('c', C-7)):
    textmm(fig, 2, y, t, fontsize=9, fontweight='bold')
D = main_calls()

# b  risk curves: M2, all queries; an accepted query whose family is absent is an error (section 5 of the protocol)
GOLD = ('gold_marchantia', 'gold_wheat', 'gold_maize')
sets = {'Main evaluation': [r for r in D if r['method'] == 'M2'],
        'Genome-wide tier (A+B)': [r for f in GOLD for r in calls(f) if r['method'] == 'M2' and r['input'] == 'full']}
out = []
j = 0
for name, R in sets.items():
    folds = sorted({r['fold'] for r in R})
    size = {f: sum(r['fold'] == f for r in R) for f in folds}
    for score, lab in (('gap', 'Score gap to second family'), ('identity', 'Identity to best hit (%)')):
        val = [(float(r[score]) if r[score] else -1, r['fold'], 1-r['ok']) for r in R]
        val.sort(key=lambda x: -x[0])
        k, e = defaultdict(int), defaultdict(int)
        micro, macro, thr = [], [], []
        for i, (v, f, bad) in enumerate(val):
            k[f] += 1
            e[f] += bad
            if i+1 < len(val) and val[i+1][0] == v:
                continue  # equal scores are accepted together
            n, b = sum(k.values()), sum(e.values())
            cov, risk = S.mean(k[g]/size[g] for g in folds), S.mean(e[g]/size[g] for g in folds)
            micro.append((n/len(val), b/n))
            macro.append((cov, risk/cov))
            thr.append(v)
            out.append((name, score, v, n, b, n/len(val), b/n, cov, risk/cov))
        ax = axmm(fig, X[j], B, 34, 44)
        for c, ls, l in ((micro, '-', 'M2, all queries pooled'), (macro, (0, (3, 1.5)), 'M2, orders or species weighted equally')):
            ax.plot([100*x for x, _ in c], [100*y for _, y in c], ls=ls, lw=1.4, color=COL['M2'] if ls == '-' else INK, label=l)
        for t in ((.2,) if score == 'gap' else (40, 55)):
            p = [q for q, v in zip(micro, thr) if v >= t][-1]
            ax.plot(100*p[0], 100*p[1], 'o', ms=4.6, color=COL['M2'], mec='white', mew=.6, zorder=4, clip_on=False)
            ax.annotate(f'≥{t}'+('' if score == 'gap' else '%'), (100*p[0], 100*p[1]), (-3, 6) if name[0] == 'M' else ((-12, 34) if t == 55 else (0, 34) if t != 40 else (0, 46)), textcoords='offset points', ha='right',
                        arrowprops=None if name[0] == 'M' else dict(arrowstyle='-', color=MUTED, lw=.5))
        ax.set(xlim=(0, 101), ylim=(0, 16), xlabel='Queries accepted (%)', title=lab)
        if score == 'gap':
            textmm(fig, X[j], B-8.5, name, fontweight='bold')
        ax.grid(axis='y', color=GRID, lw=.5)
        if j:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel('Errors among accepted (%)')
            legendmm(fig, X[0], B-16, *ax.get_legend_handles_labels(), ncol=2)
        j += 1
x = [r for r in sets['Main evaluation'] if float(r['gap'] or 0) >= .2]
assert (sum(r['known'] == '1' for r in x), sum(r['known'] == '1' and not r['ok'] for r in x), sum(r['known'] == '0' for r in x)) == (1458, 0, 9)
assert (len(out) > 100) and [o for o in out if o[0][0] == 'M' and o[1] == 'gap'][-1][3:5] == (2034, 258)
tsv('fig5b', 'evaluation score threshold accepted errors coverage_pooled risk_pooled coverage_equal_weight risk_equal_weight', out)

# c  wheat without Poales: does the gap reveal CYP99, whose family is absent
c = axmm(fig, 40, C, 104, 37)
R = [r for r in calls('gold_wheat_order') if r['method'] == 'M2' and r['input'] == 'full']
# all calls here are M2, so all have the colour of M2; the row names give the outcome (orange and green are M3 and M4 in a)
GR = [('CYP99, family absent', [r for r in R if r['truth'] == 'CYP99']),
      ('CYP723, family absent', [r for r in R if r['truth'] == 'CYP723']),
      ('Family present, called wrongly', [r for r in R if r['state'] == 'wrong']),
      ('Family present, called correctly', [r for r in R if r['ok']])]
assert sum(len(x) for _, x in GR) == len(R) == 1173 and {r['family'] for r in GR[0][1]} == {'CYP71'}
out = []
for y, (name, x) in enumerate(GR):
    v = [float(r['gap']) for r in x]
    c.plot(v, [y+((k*7) % 23-11)*.03 for k in range(len(v))], 'o', ms=2.4, color=COL['M2'], alpha=.45, mew=0, clip_on=False)
    c.plot([S.median(v)]*2, [y-.38, y+.38], color=INK, lw=1.4)
    c.text(1.03, y, f'{sum(g >= .2 for g in v):,} of {len(v):,}', transform=c.get_yaxis_transform(), va='center')
    out += [(name, r['query'], r['truth'], r['family'], r['known'], g) for r, g in zip(x, v)]
assert sum(float(r['gap']) >= .2 for r in GR[0][1]) == 12
c.axvline(.2, color=MUTED, lw=.7, ls=(0, (3, 2)))
c.text(.2, -.62, '0.2', ha='center', va='bottom', color=MUTED)
c.text(1.03, -.62, 'Gap ≥0.2', transform=c.get_yaxis_transform(), va='bottom', color=MUTED)
c.set(ylim=(3.6, -.6), xlim=(0, .95), yticks=range(4), xlabel='Score gap to second family (wheat, all Poales removed from reference, M2)')
c.set_yticklabels([n for n, _ in GR])
c.tick_params(axis='y', length=0)
tsv('fig5c', 'group query true_family called_family known gap', out)

# a  CYP750 and CYP736 scored as one family
known = [r for r in D if r['known'] == '1']
for r in known:
    r['merged'] = int(r['ok'] or {r['truth'], r['family']} == PAIR)
out = []
want = {('M2', 'merged'): (96.6, 98.9), ('M3', 'merged'): (93.2, 97.2), ('M4', 'merged'): (89.4, 94.0)}
for how, k, x, title in (('Mean of orders', 1, X[0], 'Mean of 11 orders'), ('Pooled', 2, X[2], 'All 1,904 queries pooled')):
    a = axmm(fig, x, A, 73, 20)
    for y, m in enumerate(('M2', 'M3', 'M4')):
        v = [100*acc([r for r in known if r['method'] == m], key)[k] for key in ('ok', 'merged')]
        a.plot(v, [y, y], color=LINK, lw=1.4, zorder=1)
        a.plot(v[0], y, MARK[m], mfc='white', mec=COL[m], mew=1, ms=4.2, zorder=3)
        a.plot(v[1], y, MARK[m], color=COL[m], mec='white', mew=.4, ms=4.8, zorder=3)
        a.text(v[1]+.35, y, f'+{v[1]-v[0]:.1f}', va='center', color=MUTED, bbox=dict(fc='white', ec='none', pad=.6))
        expect(f'{m} merged {how}', v[1], want[m, 'merged'][k-1])
        out.append((how, m, v[0]/100, v[1]/100, len(ORDERS) if k == 1 else 1904))
    a.set(ylim=(2.6, -.6), xlim=(87, 101), yticks=range(3), title=title, xlabel='Family correct, known families (%)')
    a.set_yticklabels(['M2', 'M3', 'M4'])
    a.tick_params(axis='y', length=0)
    a.grid(axis='x', color=GRID, lw=.5)
legendmm(fig, X[0], 4, [tuple(plt.Line2D([], [], marker=MARK[m], ls='', color=MUTED, mfc=fc, ms=3.8) for m in ('M2', 'M3', 'M4')) for fc in ('white', MUTED)],
         ['CYP736 and CYP750 as named', 'Scored as one family'], ncol=2, handler_map={tuple: HandlerTuple(None, pad=.3)}, handlelength=3)
tsv('fig5a', 'averaging method accuracy_as_named accuracy_merged n', out)
save(fig, 'fig5')
