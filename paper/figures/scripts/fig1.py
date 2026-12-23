"""Fig. 1: data and design."""
from collections import Counter, defaultdict

from figlib import HEAT, LINK, MM, MUTED, ROOT, SETC, WIDTH, axmm, legendmm, plt, rows, save, textmm, tint, tsv
import make_splits as ms
from matplotlib.colors import LogNorm
from matplotlib.patches import FancyBboxPatch

GROUPS = ['hornwort', 'liverwort', 'moss', 'lycophyte', 'fern', 'gymnosperm', 'angiosperm']

m = ms.read_meta()
eligible = {i for i, x in m.items() if x['eligible'] == '1'}
dev = {i for i in eligible if m[i]['taxid'] in ms.SPECIES}
strict = ms.clean(eligible, m)
comp = set((ROOT/'data/splits/compilation.ids').read_text().split())
gold = ms.gold_records(m)
counts = {r['fold']: r for r in rows(ROOT/'data/splits/counts.tsv')}
main = [f for f in counts if f.startswith('order_') and not f.endswith('.all')]
nmain = sum(int(counts[f]['n']) for f in main)
assert (len(m), len(eligible), len(dev), len(strict), len(comp), len(gold), nmain) == (6221, 5547, 2163, 4603, 2441, 2442, 2034)
only = strict-dev-comp

fig = plt.figure(figsize=(WIDTH, 192*MM))
TOP, HIGH, RIGHT, WIDE = 8, 174, 93, 74  # a: top and height; right column: left edge and width (mm)

# a  NCBI taxonomy (topology only, branch lengths have no meaning) and sequences per order
lineage = {}
for r in rows(ROOT/'data/named_records/taxonomy.tsv'):
    if r['order'] and r['lineage']:
        lin = r['lineage'].split('; ')
        lineage[r['order']] = lin[lin.index('Embryophyta'):lin.index(r['order'])+1]
order_of = {i: m[i]['order'] for i in strict | dev}
grp = {m[i]['order']: m[i]['taxon_group'] for i in order_of}
tree = {}
for o in grp:
    d = tree
    for t in lineage[o]:
        d = d.setdefault(t, {})
rank = {'Anthocerotophyta': 0, 'Marchantiophyta': 1, 'Bryophyta': 2, 'Tracheophyta': 3, 'Lycopodiopsida': 0, 'Euphyllophyta': 1,
        'Polypodiopsida': 0, 'Spermatophyta': 1, 'Acrogymnospermae': 0, 'Magnoliopsida': 1}
leaves, seg = [], []


def draw(name, d):
    """Return (y, height); nodes with one child are skipped."""
    while len(d) == 1:
        name, d = next(iter(d.items()))
    if not d:
        leaves.append(name)
        return len(leaves)-1, 0
    kids = [draw(k, d[k]) for k in sorted(d, key=lambda k: (rank.get(k, 9), k))]
    h = max(x[1] for x in kids)+1
    seg.append(((min(y for y, _ in kids), max(y for y, _ in kids)), h, kids))
    return sum(y for y, _ in kids)/len(kids), h


_, top = draw('Embryophyta', tree)
at = axmm(fig, 3, TOP, 17, HIGH)
for (a, b), h, kids in seg:
    at.plot([-h, -h], [a, b], color=MUTED, lw=.7)
    for y, k in kids:
        at.plot([-h, -k], [y, y], color=MUTED, lw=.7)
at.set(ylim=(len(leaves)-.4, -.6), xlim=(-top-.2, 0))
at.axis('off')
ab = axmm(fig, 45, TOP, 26, HIGH)
sets = {'Development': dev, 'Test, compilation': comp, 'Reference only': only}
n = {k: Counter(order_of[i] for i in v) for k, v in sets.items()}
left = [0]*len(leaves)
for k in sets:
    v = [n[k][o] for o in leaves]
    ab.barh(range(len(leaves)), v, left=left, color=SETC[k], height=.72, label=k, edgecolor='white', linewidth=.3)
    left = [a+b for a, b in zip(left, v)]
evaluated = {f[6:] for f in main}
for y, (o, t) in enumerate(zip(leaves, left)):
    ab.text(t+8, y, str(t), va='center', color=MUTED)
ab.set(ylim=(len(leaves)-.4, -.6), xlim=(0, 700), yticks=range(len(leaves)), xlabel='Sequences')
ab.set_yticklabels([o+('*' if o in evaluated else '') for o in leaves])
ab.tick_params(axis='y', length=0)
for g in GROUPS:
    ys = [y for y, o in enumerate(leaves) if grp[o] == g]
    if ys[0]:
        ab.plot([0, 1.6], [ys[0]-.5]*2, transform=ab.get_yaxis_transform(), color=LINK, lw=.5, clip_on=False)
    ab.text(1.02, (ys[0]+ys[-1])/2, g, transform=ab.get_yaxis_transform(), va='center')
legendmm(fig, 9, 4, *ab.get_legend_handles_labels(), ncol=3, columnspacing=1.2, handlelength=1, handletextpad=.5)
for t, x, y in (('a', 2, 4), ('b', RIGHT-4, 4), ('c', RIGHT-4, 63), ('d', RIGHT-4, 137)):
    textmm(fig, x, y, t, fontsize=9, fontweight='bold')
tsv('fig1a', 'order group evaluated_order development test_compilation reference_only total',
    [(o, grp[o], int(o in evaluated), *(n[k][o] for k in sets), t) for o, t in zip(leaves, left)])

# b  family by major group
ref = strict | dev
cell = Counter((m[i]['family'], m[i]['taxon_group']) for i in ref)
fam = defaultdict(set)
for i in ref:
    fam[m[i]['family']].add(m[i]['taxon_group'])
clan = {m[i]['family']: m[i]['clan'] for i in ref}
size = Counter(m[i]['clan'] for i in ref)
order = sorted(fam, key=lambda f: (-size[clan[f]], clan[f], -len(fam[f]), [g not in fam[f] for g in GROUPS], int(f[3:])))
big = [c for c, _ in size.most_common() if sum(clan[f] == c for f in order) >= 12]
b = axmm(fig, RIGHT+22, TOP+3, WIDE-22, 34)
im = b.imshow([[cell[f, g] or float('nan') for f in order] for g in GROUPS], aspect='auto', cmap=HEAT, norm=LogNorm(.5, 400), interpolation='nearest')
b.set(yticks=range(7), yticklabels=[f'{g} ({sum(g in s for s in fam.values())})' for g in GROUPS])
b.tick_params(length=0)
pos = 0
ticks = []
while pos < len(order):
    c = clan[order[pos]]
    k = sum(clan[f] == c for f in order)
    if pos and (c in big or clan[order[pos-1]] in big):  # no line between small clans, it would cover the cells
        b.axvline(pos-.5, color=MUTED, lw=.4)
    if c in big:
        ticks.append((pos+k/2-.5, f'clan {c}'))
    pos += k
b.set_xticks([t for t, _ in ticks], [c for _, c in ticks])
b.set_xlabel(f'{len(order)} families, grouped by clan\n(clans with ≥12 families named)')
for s in b.spines.values():
    s.set_visible(True)
cb = fig.colorbar(im, cax=axmm(fig, RIGHT+WIDE-24, 3, 24, 2), ticks=[1, 10, 100], format='%d', orientation='horizontal')
cb.ax.minorticks_off()
textmm(fig, RIGHT+WIDE-26, 4, 'Sequences', ha='right')
one = sum(len(s) == 1 for s in fam.values())
tsv('fig1b', 'family clan n_groups '+' '.join(GROUPS), [(f, clan[f], len(fam[f]), *(cell[f, g] for g in GROUPS)) for f in order])


def box(ax, x, y, w, h, text, fc='white'):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=.8', fc=fc, ec=MUTED, lw=.6, clip_on=False))
    ax.text(x+w/2, y+h/2, text, ha='center', va='center', linespacing=1.2)


def arrow(ax, a, b):
    ax.annotate('', b, a, arrowprops=dict(arrowstyle='-|>', color=MUTED, lw=.7, mutation_scale=6, shrinkA=0, shrinkB=0))


def board(y, h):
    """A diagram in the right column; units are mm, y points up."""
    ax = axmm(fig, RIGHT, y, WIDE, h)
    ax.set(xlim=(0, WIDE), ylim=(0, h))
    ax.axis('off')
    return ax


DEV, TEST = tint(SETC['Development'], .45), tint(SETC['Test, compilation'], .45)

# c  flow of records
c = board(66, 63)
fail = Counter(r['first_exclusion'] for r in rows(ROOT/'data/named_records/eligibility.tsv') if r['eligible'] != '1')
rescued = len(eligible)-sum(r['eligible'] == '1' for r in rows(ROOT/'data/named_records/eligibility.tsv'))
raw = [(g['code'], r) for g in rows(ms.GOLD) for r in rows(ms.EXT/g['code']/'records.tsv')]
raw_gold = len(raw)
drop = Counter('short' if int(r['length']) < 400 else 'name' for _, r in raw if int(r['length']) < 400 or not ms.FULL.fullmatch(r['name']))
drop['isoform'] = raw_gold-len(gold)-sum(drop.values())   # passed both rules, but the gene has a longer protein
assert drop == {'short': 170, 'name': 48, 'isoform': 4}, drop
goldsp = {x['taxid'] for x in gold.values()}
held = len({i for i in strict-dev if m[i]['taxid'] in goldsp})
box(c, 0, 54, 48, 9, f'Collected named land-plant P450s\n{len(m):,}')
box(c, 0, 38, 48, 9, f'Eligible {len(eligible):,}\n(= broad reference)')
box(c, 14, 17, 34, 14, f'Strict reference {len(strict):,}\n= {len(dev & strict):,} development\n+ {len(comp):,} test\n+ {len(only)} reference only')
box(c, 0, 0, 20, 11, f'Development\n{len(dev):,}\n10 species', fc=DEV)
box(c, 22, 0, 26, 11, f'Test, compilation\n{len(comp):,}\n({nmain:,} in 11 orders*)', fc=TEST)
box(c, 50, 54, 24, 9, f'Isolated genome\nsurveys {raw_gold:,}')
box(c, 50, 0, 24, 11, f'Test, genome-wide\n{len(gold):,}\n6 species', fc=TEST)
arrow(c, (15.5, 54), (15.5, 47))
arrow(c, (15.5, 38), (15.5, 31))
arrow(c, (7, 38), (7, 11))
arrow(c, (35, 17), (35, 11))
arrow(c, (52.5, 54), (52.5, 11))
c.text(17, 50.5, f'−{len(m)-len(eligible)}: duplicate, taxon, quality', va='center', color=MUTED)
c.text(17, 34.5, f'−{len(eligible)-len(strict)}: label, dedup.', va='center', color=MUTED)
for k, t in enumerate((f'−{raw_gold-len(gold)}:', f'{drop["short"]} under 400 aa', f'{drop["name"]} partial name', f'{drop["isoform"]} extra isoforms')):
    c.text(54, 36-3*k, t, va='baseline', color=MUTED)
tsv('fig1c', 'step n note', [
    ('collected', len(m), ''), ('eligible_broad_reference', len(eligible), f'{rescued} Azolla records rescued by spelling correction'),
    *[(f'excluded_{k}', v-(rescued if k == 'unresolved_taxon' else 0), 'first failing rule') for k, v in fail.most_common()],
    ('strict_reference', len(strict), ''), ('development', len(dev), f'{len(dev-strict)} of them are not in the strict reference'),
    ('development_in_strict_reference', len(dev & strict), ''), ('strict_not_development', len(strict-dev), ''), ('of_which_gold_species', held, 'reference only, never compilation queries'),
    ('test_compilation', len(comp), ''), ('test_compilation_main_11_orders', nmain, 'orders with >=30 queries'),
    ('genome_survey_records', raw_gold, '6 species'), ('genome_survey_excluded_short', drop['short'], 'under 400 aa'),
    ('genome_survey_excluded_name', drop['name'], '400 aa or longer, no complete member name'), ('genome_survey_excluded_isoform', drop['isoform'], 'gene already represented by a longer protein'), ('test_genome_wide', len(gold), '')])

# d  the splits
d = board(135, 47)
txt = [('Leave one order out\n(main, 11 folds)', 'order X', 'strict reference\n− order X'),
       ('Leave one major\ngroup out (6)', 'group G', 'strict reference\n− group G'),
       ('Genome-wide\nspecies (6 + 3)', 'species S', 'reference − S\n(or − its order)'),
       ('Coverage control\n(20 draws)', 'order X', 'true family kept\nin 1 species')]
for y, (t, q, r) in zip((33, 22, 11, 0), txt):
    d.text(0, y+4.5, t, va='center', linespacing=1.2)
    box(d, 28, y, 14, 9, q, fc=TEST)
    box(d, 48, y, 26, 9, r)
    arrow(d, (42, y+4.5), (48, y+4.5))
d.text(35, 45, 'Queries', ha='center', va='center', color=MUTED)
d.text(61, 45, 'Reference', ha='center', va='center', color=MUTED)
tsv('fig1d', 'fold n_query n_reference family_known family_absent known_in_2plus_species', [(k, r['n'], r['ref'], r['K'], r['U'], r['K2']) for k, r in counts.items()])
print('families', len(order), 'in one major group only', one, 'orders', len(leaves), 'gold species in strict reference', held)
save(fig, 'fig1')
