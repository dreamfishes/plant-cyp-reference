"""Shared by the figures: read the results of the test run, set the style, save SVG/PDF and the data behind each panel.
Run from the top folder: uv run --with matplotlib python figures/scripts/fig1.py"""
import csv
import math
import statistics as S
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.colors
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/'methods'), str(ROOT/'methods/benchmark')]
import numbering

OUT = ROOT/'figures'
FOLDS = ROOT/'results/test_run/folds'
MM = 1/25.4
WIDTH = 170*MM


def tint(c, k):
    """Mix a colour with white: k=1 is the colour, k=0 is white."""
    return '#'+''.join(f'{round(255-(255-int(c[i:i+2], 16))*k):02x}' for i in (1, 3, 5))


# The palette. All figures use only these colours, their tints and white.
GREEN, ORANGE, PURPLE, GRAY, BLACK = '#1b9e77', '#d95f02', '#7570b3', '#7f7f7e', '#000000'
ORANGE2, PURPLE2, BLUE = '#fc8d62', '#8da0cb', '#1f78b4'
INK, MUTED, GRID, LINK = BLACK, tint(BLACK, .65), tint(GRAY, .2), tint(GRAY, .45)
COL = {'M1': BLACK, 'M2': PURPLE, 'M3': ORANGE, 'M4': GREEN}
MARK = {'M1': 's', 'M2': 'o', 'M3': '^', 'M4': 'D'}
NAME = {'M1': 'Arabidopsis-only blastp (M1)', 'M2': 'Multi-species blastp (M2)', 'M3': 'Family HMMs (M3)', 'M4': 'Tree placement (M4)'}
# Green and mid grey look alike to red-green colour-blind readers, so only a darker and a lighter grey are used. Orange and green are
# also M3 and M4: a panel that shows these methods does not use them for the outcome.
OUTCOME = {'correct': GREEN, 'wrong': ORANGE, 'abstained': LINK, 'family absent': MUTED}
SETC = {'Development': PURPLE2, 'Test, compilation': ORANGE2, 'Reference only': LINK}
# Groups of CYP736/750 in Fig. 4: not the purple, orange and green of M2, M3 and M4. Pale colours fill areas only; angiosperm 736 is an open box.
CLADE = {'736Q': BLACK, '750A': BLUE, 'other 750': '#a6cee3', 'other 736': '#b2df8a', 'angiosperm 736': '#ffffff', 'outgroup': LINK}
HEAT = matplotlib.colors.LinearSegmentedColormap.from_list('heat', ['#ffffff', BLUE])
HEAT.set_bad('#ffffff')  # empty cells white: if transparent, some PDF viewers draw grey lines at the edges
PAIR = {'CYP750', 'CYP736'}

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 7,
    'axes.titlesize': 7.5, 'axes.labelsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .6, 'axes.edgecolor': MUTED,
    'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.major.size': 2, 'ytick.major.size': 2,
    'axes.axisbelow': True, 'legend.frameon': False, 'svg.fonttype': 'none', 'pdf.fonttype': 42,
    'axes.titlelocation': 'left', 'svg.hashsalt': 'plant-cyp', 'text.color': INK, 'axes.labelcolor': INK})


def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def meta():
    return {r['id']: r for r in rows(ROOT/'data/named_records/records.tsv')}


def calls(fold):
    """Calls of one split. ok: strict score against the published name; an abstention is not correct."""
    out = numbering.table(FOLDS/fold/'calls.tsv')
    for r in out:
        r['ok'] = int(r['right'])
        r['state'] = ('family absent' if r['known'] == '0' else 'correct' if r['ok']
                      else 'abstained' if not r['family'] else 'wrong')
    return out


ORDERS = sorted((p.name for p in FOLDS.glob('order_*') if not p.name.endswith('.all')),
                key=lambda f: ['Ginkgoales', 'Araucariales', 'Cupressales', 'Pinales', 'Polypodiales', 'Salviniales',
                               'Lycopodiales', 'Jungermanniales', 'Porellales', 'Ptilidiales', 'Marchantiales'].index(f[6:]))


def main_calls():
    return [r for f in ORDERS for r in calls(f) if r['input'] == 'full']


def acc(rs, key='ok'):
    """Per split, mean of splits, pooled: {fold: (hits, n)}, macro, micro (fractions)."""
    d = {}
    for r in rs:
        h, n = d.get(r['fold'], (0, 0))
        d[r['fold']] = (h+r[key], n+1)
    return d, math.fsum(h/n for h, n in d.values())/len(d), sum(h for h, _ in d.values())/sum(n for _, n in d.values())


def expect(name, got, want, tol=.051):
    """Compare with the reported number and stop if they differ."""
    if abs(got-want) > tol:
        raise SystemExit(f'MISMATCH {name}: figure {got}, reported {want}')
    print(f'ok  {name}: {round(got, 2)}')


def tsv(name, fields, data):
    with open(OUT/f'{name}.tsv', 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(fields.split())
        for r in data:
            w.writerow([f'{x:.6g}' if isinstance(x, float) else x for x in r])


def axmm(fig, x, y, w, h):
    """Axes placed in mm; (x, y) is the upper left corner, measured from the upper left of the figure."""
    W, H = (v/MM for v in fig.get_size_inches())
    return fig.add_axes([x/W, 1-(y+h)/H, w/W, h/H])


def textmm(fig, x, y, s, **k):
    """Text placed in mm; y is the middle of the text."""
    W, H = (v/MM for v in fig.get_size_inches())
    return fig.text(x/W, 1-y/H, s, va='center', **k)


def legendmm(fig, x, y, *a, **k):
    """Legend placed in mm; (x, y) is the left end and the middle of its first line."""
    W, H = (v/MM for v in fig.get_size_inches())
    return fig.legend(*a, loc='upper left', bbox_to_anchor=(x/W, 1-(y-1.35)/H), borderaxespad=0, borderpad=0, **k)


def panel(ax, letter, title='', dx=-18, dy=6):
    ax.annotate(letter, (0, 1), (dx, dy), xycoords='axes fraction', textcoords='offset points', fontsize=9, fontweight='bold', va='bottom', annotation_clip=False)
    if title:
        ax.set_title(title, pad=6)


def save(fig, name):
    for ext, md in (('svg', {'Date': None}), ('pdf', {'CreationDate': None})):
        fig.savefig(OUT/f'{name}.{ext}', metadata=md)
    png = ROOT/'figures/png'  # for the Word file
    png.mkdir(parents=True, exist_ok=True)
    fig.savefig(png/f'{name}.png', dpi=300)
    small = {round(t.get_fontsize(), 1) for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip() and t.get_visible() and t.get_fontsize() < 7}
    assert not small, f'text below 7 pt: {small}'
    print('saved', name, [round(x/MM) for x in fig.get_size_inches()], 'mm')
