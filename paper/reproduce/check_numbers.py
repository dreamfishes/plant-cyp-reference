"""Check every result number in the manuscript against the source tables.

python3 reproduce/check_numbers.py            recompute every key in results/numbers.tsv and check
                                                       the value, and that the sentence is still in draft1.md
python3 reproduce/check_numbers.py render SRC turn a tagged source ([[literal|key]]) into draft1.md + numbers.tsv
python3 reproduce/check_numbers.py test       self-check of the comparison rule
Standard library only; run from anywhere. Exits non-zero on any mismatch.
"""
import collections as C
import csv
import math
import random
import re
import statistics as S
import sys
from pathlib import Path

R = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(R/'methods'))
import evaluate
import numbering
DRAFT, TSV = R/'manuscript/draft1.md', R/'results/numbers.tsv'
FIELDS = ['location', 'sentence', 'value', 'source_file', 'source_or_algorithm', 'status', 'key', 'recomputed', 'check']
PRE, EXP, DAT = 'prespecified', 'exploratory', 'descriptive (dataset or design)'
FO = 'results/test_run/folds'
ORD = 'Ginkgoales Araucariales Cupressales Pinales Polypodiales Salviniales Lycopodiales Jungermanniales Porellales Ptilidiales Marchantiales'.split()
PAIR = {'CYP736', 'CYP750'}
facts = {}


def rd(p):
    if str(p).startswith('results/test_run/'):
        return numbering.table(R/p)
    with open(R/p) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def put(key, value, src, algo, status):
    assert key not in facts, key
    facts[key] = (float(value), src, algo, status)


def boot(v):
    """Protocol v3 section 7: 10,000 resamples of folds, percentile interval, frozen seed. v follows ORD;
    it is put in alphabetical order first, as in methods/benchmark/aggregate.py, because the draws depend on it."""
    if len(v) == len(ORD):
        v = [x for _, x in sorted(zip(ORD, v))]
    rng = random.Random(20261221)
    x = sorted(math.fsum(rng.choices(v, k=len(v)))/len(v) for _ in range(10000))
    return S.mean(v), x[249], x[9749]


def pct(xs):
    xs = list(xs)
    return 100*sum(xs)/len(xs)


def load():
    rec = {r['id']: r for r in rd('data/named_records/records.tsv')}
    el = rd('data/named_records/eligibility.tsv')
    tax = {r['species']: r for r in rd('data/named_records/taxonomy.tsv')}
    ids = lambda n: set((R/f'data/splits/{n}').read_text().split())

    # ---- dataset
    P, T = 'data/named_records/records.tsv', 'data/named_records/eligibility.tsv'
    put('n.records', len(rec), P, 'row count', DAT)
    put('n.families_all', len({r['family'] for r in rec.values()}), P, 'distinct family', DAT)
    put('n.labels', len({r['species'] for r in rec.values()}), P, 'distinct species label', DAT)
    fig = {r['step']: r for r in rd('figures/fig1c.tsv')}
    for k, s in dict(eligible='eligible_broad_reference', strict='strict_reference', dev='development', comp='test_compilation',
                     main='test_compilation_main_11_orders', survey='genome_survey_records', gold='test_genome_wide',
                     goldref='of_which_gold_species').items():
        put('n.'+k, fig[s]['n'], 'figures/fig1c.tsv', f'step={s}', DAT)
    put('n.excluded', len(rec)-int(fig['eligible_broad_reference']['n']), 'figures/fig1c.tsv', 'collected minus eligible_broad_reference', DAT)
    put('n.labelfilter', int(fig['eligible_broad_reference']['n'])-int(fig['strict_reference']['n']), 'figures/fig1c.tsv', 'eligible_broad_reference minus strict_reference', DAT)
    put('n.azolla', 107, 'figures/fig1c.tsv', 'note of eligible_broad_reference', DAT)
    assert '107 Azolla' in fig['eligible_broad_reference']['note']
    q = {o: ids(f'order_{o}.query.ids') for o in ORD}
    strict = q['Pinales'] | ids('order_Pinales.ref.ids')
    assert len(strict) == int(fig['strict_reference']['n'])
    dev = set((R/'data/splits/development.ids').read_text().split())
    put('n.devextra', len(dev-strict), 'data/splits/development.ids', 'development records not in the strict reference', DAT)
    f1 = rd('figures/fig1b.tsv')
    put('n.families_fig', len(f1), 'figures/fig1b.tsv', 'row count', DAT)
    allq = set().union(*q.values())
    put('n.hansen_main', sum(rec[i]['source'].startswith('Hansen') for i in allq), P, 'source starts with Hansen, ids in data/splits/order_*.query.ids', DAT)
    put('n.species_main', len({tax[rec[i]['species']]['taxid'] for i in allq}), 'data/named_records/taxonomy.tsv', 'distinct taxid of the 11 query lists', DAT)
    put('n.noM', sum('no_initial_M' in rec[i]['flags'] for i in allq), P, 'flag no_initial_M among main queries', DAT)
    ath = [i for i in rec if rec[i]['species'] == 'Arabidopsis thaliana']
    athref = [i for i in ath if i in strict]
    lostfam = {rec[i]['family'] for i in ath}-{rec[i]['family'] for i in athref}
    assert lostfam == {'CYP711', 'CYP718', 'CYP720', 'CYP721'}
    put('ath.ref', len(athref), P, 'Arabidopsis records in the strict reference', DAT)
    put('ath.families', len({rec[i]['family'] for i in athref}), P, 'distinct families of those records', DAT)
    put('ath.lostfam', len(lostfam), T, 'families whose only Arabidopsis record fails incomplete_name', DAT)
    for r in rd('methods/benchmark/gold.tsv'):
        put(f'gold.{r["code"]}.n', len(ids(f'gold_{r["code"]}.query.ids')), 'data/splits', f'gold_{r["code"]}.query.ids', DAT)
    put('gold.AB.n', sum(facts[f'gold.{c}.n'][0] for c in ('marchantia', 'wheat', 'maize')), 'data/splits', 'marchantia + wheat + maize', DAT)

    # ---- main evaluation
    D = [r for o in ORD for r in rd(f'{FO}/order_{o}/calls.tsv')]
    for r in D:
        r['order'] = r['fold'][6:]
        r['ok'] = r['right'] == '1'
    by = {m: [r for r in D if r['method'] == m] for m in ('M1', 'M2', 'M2_40', 'M3', 'M4')}
    known = {m: [r for r in v if r['known'] == '1'] for m, v in by.items()}
    src = f'{FO}/order_*/calls.tsv'
    put('main.known', len(known['M2']), src, 'M2 rows with known=1', DAT)
    put('main.absent', len(by['M2'])-len(known['M2']), src, 'M2 rows with known=0', DAT)
    put('main.families', len({r['truth'] for r in by['M2']}), src, 'distinct truth', DAT)
    fold = {}
    for m in by:
        for scope, v in (('known', known[m]), ('end', by[m])):
            fold[m, scope] = {o: pct(r['ok'] for r in v if r['order'] == o) for o in ORD}
            put(f'{m}.{scope}.macro', S.mean(fold[m, scope].values()), src, f'{m}, {scope}: mean over 11 orders of right=1', PRE)
            put(f'{m}.{scope}.micro', pct(r['ok'] for r in v), src, f'{m}, {scope}: pooled right=1', PRE)
        put(f'{m}.hits', sum(r['ok'] for r in known[m]), src, f'{m}: count right=1', PRE)
        put(f'{m}.wrong', sum(not r['ok'] and r['code'] not in ('low_lwr', 'below40') for r in known[m]), src, f'{m}, known: right=0 with a family called', EXP)
        put(f'{m}.abstain', sum(r['code'] == 'low_lwr' for r in known[m]), src, f'{m}, known: code low_lwr', EXP)
        put(f'{m}.clanwrong', sum(r['clan_right'] != '1' for r in by[m]), src, f'{m}: clan_right=0', PRE)
        for o in ORD:
            put(f'{m}.{o}', fold[m, 'known'][o], src, f'{m}, {o}, known: pooled right=1', PRE)
            put(f'{m}.{o}.hits', sum(r['ok'] for r in known[m] if r['order'] == o), src, f'{m}, {o}, known: count right=1', PRE)
    for r in rd('results/test_run/orders.tsv'):
        if r['metric'] == 'known' and r['method'] != 'M1':
            put(f'{r["method"]}.species', 100*float(r['species_equal']), 'results/test_run/orders.tsv', f'{r["method"]}, known, species_equal', PRE)
    for o in ORD:
        put(f'{o}.K', sum(r['order'] == o for r in known['M2']), src, f'{o}: known queries', DAT)
        put(f'{o}.n', len(q[o]), 'data/splits', f'order_{o}.query.ids', DAT)
        put(f'{o}.absent', sum(r['order'] == o and r['known'] == '0' for r in by['M2']), src, f'{o}: known=0', DAT)
    put('fold.minK', min(facts[f'{o}.K'][0] for o in ORD), src, 'smallest fold, known queries', DAT)
    put('fold.maxK', max(facts[f'{o}.K'][0] for o in ORD), src, 'largest fold, known queries', DAT)
    b = {(r['metric'], r['method'], r['baseline']): r for r in rd('results/test_run/bootstrap.tsv')}
    for name, k in (('M3M2', ('known', 'M3', 'M2')), ('M4M2', ('known', 'M4', 'M2')), ('M2M1', ('end', 'M2', 'M1'))):
        for f in ('delta', 'lo', 'hi'):
            put(f'{name}.{f}', 100*float(b[k][f]), 'results/test_run/bootstrap.tsv', ' '.join(k)+f' {f}', PRE)
    cov = rd('results/test_run/coverage_bootstrap.tsv')[0]
    for f in ('delta', 'lo', 'hi'):
        put(f'cov.{f}', 100*float(cov[f]), 'results/test_run/coverage_bootstrap.tsv', f, PRE)

    # Arabidopsis-only reference
    own = [r for r in known['M1'] if r['own_known'] == '1']
    put('M1.own', len(own), src, 'M1 rows with own_known=1', EXP)
    put('M1.own.hits', sum(r['ok'] for r in own), src, 'of those, right=1', EXP)
    put('M1.own.micro', pct(r['ok'] for r in own), src, 'pooled', EXP)
    put('M1.own.macro', S.mean(pct(r['ok'] for r in own if r['order'] == o) for o in ORD), src, 'mean over orders', EXP)
    ownq = {(r['order'], r['query']) for r in own}
    put('M2.own.hits', sum(r['ok'] for r in known['M2'] if (r['order'], r['query']) in ownq), src, 'M2 right=1 on the same queries', EXP)
    put('M1.notown', len(known['M1'])-len(own), src, 'known queries whose family has no Arabidopsis record', EXP)
    lost = [r for r in by['M1'] if r['truth'] in lostfam]
    put('M1.filtered', len(lost), src, 'queries of CYP711, 718, 720, 721 (Arabidopsis record removed by the name filter)', EXP)
    put('M1.filtered720', sum(r['truth'] == 'CYP720' for r in lost), src, 'of those, CYP720', EXP)
    cred = [S.mean(100*(r['ok'] or r['truth'] in lostfam) for r in by['M1'] if r['order'] == o) for o in ORD]
    put('M2M1.credited', S.mean(fold['M2', 'end'][o]-c for o, c in zip(ORD, cred)), src, 'M2 minus M1 end to end if M1 is credited with all of them', EXP)
    cw = [r for r in by['M1'] if r['clan_right'] != '1']
    assert {r['true_clan'] for r in cw} == {'711', '727', '746', '7020'}
    put('M1.clan711', sum(r['true_clan'] == '711' for r in cw), src, 'M1 wrong clan, true clan 711', EXP)

    # coverage control
    c = {r['order']: r for r in rd('figures/fig2c.tsv')}
    put('cov.n', c['micro']['n_queries'], 'figures/fig2c.tsv', 'micro n_queries', DAT)
    for k, f in (('all', 'accuracy_all_species'), ('one', 'accuracy_one_species')):
        put(f'cov.{k}.macro', 100*float(c['macro'][f]), 'figures/fig2c.tsv', f'macro {f}', PRE)
        put(f'cov.{k}.micro', 100*float(c['micro'][f]), 'figures/fig2c.tsv', f'micro {f}', PRE)
    d = {(r['kept_species'], r['order']): r for r in rd('figures/fig2d.tsv')}
    for k, s in (('same', 'Same subfamily kept'), ('other', 'Only other subfamilies kept')):
        put(f'sub.{k}.micro', 100*float(d[s, 'micro']['accuracy']), 'figures/fig2d.tsv', f'{s}, micro', EXP)
        put(f'sub.{k}.macro', 100*float(d[s, 'macro']['accuracy']), 'figures/fig2d.tsv', f'{s}, macro', EXP)
        put(f'sub.{k}.hits', d[s, 'micro']['hits'], 'figures/fig2d.tsv', f'{s}, micro hits', EXP)
        put(f'sub.{k}.n', d[s, 'micro']['query_draws'], 'figures/fig2d.tsv', f'{s}, micro query_draws', EXP)
    # kept species: same major plant group as the query, or another one
    kept = {(r['fold'], r['draw'], i): r['keep_taxid'] for r in rd('data/splits/coverage.tsv') for i in r['query_ids'].split(',')}
    group_of = {tax[r['species']]['taxid']: r['taxon_group'] for r in rec.values()}
    group_of |= {x['taxid']: next(r['taxon_group'] for r in rec.values() if r['species'] == x['original']) for x in rd('data/named_records/species_label_fixes.tsv')}
    rel = {True: [], False: []}
    for o in ORD:
        for r in rd(f'results/test_run/controls/coverage_order_{o}.tsv'):
            rel[group_of[kept['order_'+o, r['draw'], r['query']]] == rec[r['query']]['taxon_group']].append(r['right'] == '1')
    assert (len(rel[True]), len(rel[False])) == (19631, 16809)
    for k, same in (('same', True), ('other', False)):
        put(f'major.{k}', pct(rel[same]), 'results/test_run/controls', f'coverage_order_*: right=1, kept species in {"the same" if same else "another"} major group, pooled', EXP)
    def grab(key, text, pat, src, status, group=1):
        m = re.search(pat, text)
        assert m, key
        put(key, m.group(group), src, f'regex {pat}', status)
    put('lost.M2', facts['main.absent'][0]+facts['M2.wrong'][0], src, 'M2 absent + wrong', EXP)
    # absent families: any record in another order, before eligibility and label filters
    orders_of = C.defaultdict(set)
    for r in rec.values():
        orders_of[r['family']].add(tax.get(r['species'], {}).get('order'))
    # Taxa whose misspelt names have no order in taxonomy.tsv; all belong to the held-out order of the query.
    genus = dict(Azolla='Salviniales', Riccia='Marchantiales', Lycopodiella='Lycopodiales', Huperzia='Lycopodiales', Myriopteris='Polypodiales')
    for r in rec.values():
        if '' in orders_of[r['family']] and not tax[r['species']]['order']:
            orders_of[r['family']].add(genus.get(r['species'].split()[0], 'unknown'))
    ab = [r for r in by['M2'] if r['known'] == '0']
    x = sum(bool(orders_of[r['truth']]-{r['order'], None, ''}) for r in ab)
    put('absent.elsewhere', x, P, 'absent queries whose family has any collected record in another order', EXP)
    put('absent.nowhere', len(ab)-x, P, 'the rest', EXP)
    for k, sp in (('ge40', lambda r: float(r['identity']) >= 40), ('gap', lambda r: float(r['gap']) >= .2), ('clanok', lambda r: r['clan_right'] == '1')):
        put(f'absent.{k}', sum(map(sp, ab)), src, f'M2, known=0, {k}', EXP)

    # M4
    k6 = known['M4']
    ab6 = [r for r in k6 if r['code'] == 'low_lwr']
    put('M4.lost', facts['M4.wrong'][0]+len(ab6), src, 'M4 known, right=0', EXP)
    put('M4.unl99', sum(float(r['unlabelled'] or 0) > .99 for r in ab6), src, 'low_lwr with unlabelled > 0.99', EXP)
    put('M4.unl99.pct', pct(float(r['unlabelled'] or 0) > .99 for r in ab6), src, 'share of low_lwr', EXP)
    put('M4.ab86', sum(r['truth'] == 'CYP86' for r in ab6), src, 'low_lwr, truth CYP86', EXP)
    put('M4.abother', sum(r['truth'] != 'CYP86' for r in ab6), src, 'low_lwr, truth not CYP86', EXP)
    put('M4.outside', sum(r['code'] == 'outside_tree' for r in by['M4']), src, 'code outside_tree', PRE)
    tp = [r for o in ORD for r in rd(f'{FO}/order_{o}/tree_pairs.tsv') if r['input'] == 'full' and r['known'] == '1']
    TP = f'{FO}/order_*/tree_pairs.tsv'
    put('tree.n', len(tp), TP, 'full length, known=1', PRE)
    put('tree.diff', S.mean(S.mean(100*(int(r['m4_right'])-int(r['m2_right'])) for r in tp if r['fold'] == 'order_'+o) for o in ORD), TP, 'mean over orders of M4 minus M2', EXP)
    hard = {m: [pct(not r['ok'] and r['code'] != 'low_lwr' for r in known[m] if r['order'] == o) for o in ORD] for m in ('M2', 'M4')}
    hd = [a-b for a, b in zip(hard['M4'], hard['M2'])]
    for k, v in zip(('delta', 'lo', 'hi'), boot(hd)):
        put(f'hard.{k}', v, src, f'wrong calls only, M4 minus M2, bootstrap over orders, {k}', EXP)
    for o, v in zip(ORD, hd):
        put(f'hard.{o}', v, src, f'wrong calls only, M4 minus M2, {o}', EXP)
    dif = [fold['M4', 'known'][o]-fold['M2', 'known'][o] for o in ORD]
    for o in ('Lycopodiales', 'Marchantiales'):
        put(f'loo.{o}.hi', boot([v for p, v in sorted(zip(ORD, dif)) if p != o])[2], src, f'M4 minus M2 without {o}, upper limit', EXP)
    B = rd('results/local_trees/B_queries.tsv')
    para = [r for r in B if r['verdict'] == 'true paraphyly']
    put('B.para', len(para), 'results/local_trees/B_queries.tsv', 'verdict true paraphyly', EXP)
    put('B.root', len(B)-len(para), 'results/local_trees/B_queries.tsv', 'other verdicts (root branch)', EXP)
    put('B.alrt.min', min(float(r['sh_alrt']) for r in para), 'results/local_trees/B_queries.tsv', 'min SH-aLRT', EXP)
    put('B.alrt.max', max(float(r['sh_alrt']) for r in para), 'results/local_trees/B_queries.tsv', 'max SH-aLRT', EXP)
    put('B.uf', min(float(r['ufboot']) for r in para), 'results/local_trees/B_queries.tsv', 'min UFBoot', EXP)
    # small families
    refn = {o: C.Counter(rec[i]['family'] for i in ids(f'order_{o}.ref.ids')) for o in ORD}
    for lab, lo, hi in (('1', 1, 1), ('2', 2, 2), ('3', 3, 5)):
        for m in ('M2', 'M3', 'M4'):
            v = [r['ok'] for r in known[m] if r['truth'] not in PAIR | {'CYP829'} and lo <= refn[r['order']][r['truth']] <= hi]
            put(f'small{lab}.{m}', pct(v), src, f'{m}, families with {lo}-{hi} reference records, without CYP736, 750, 829', EXP)
        put(f'small{lab}.n', len(v), src, 'same set, n', EXP)
    put('ref829', refn['Marchantiales']['CYP829'], 'data/splits/order_Marchantiales.ref.ids', 'CYP829 records', DAT)
    put('ref828', refn['Marchantiales']['CYP828'], 'data/splits/order_Marchantiales.ref.ids', 'CYP828 records', DAT)

    # CYP736 / CYP750
    pr = lambda r: {r['truth'], r['family']} == PAIR
    Q = lambda r: r['truth'] == 'CYP736' and rec[r['query']]['subfamily'] == 'CYP736Q'
    for m in ('M2', 'M3', 'M4'):
        v = [r for r in known[m] if r['truth'] == 'CYP750']
        put(f'{m}.750', sum(r['ok'] for r in v), src, f'{m}, truth CYP750, right=1', EXP)
        put(f'{m}.750.Pinales', sum(r['ok'] for r in v if r['order'] == 'Pinales'), src, f'{m}, truth CYP750, Pinales', EXP)
        put(f'{m}.pair', sum(map(pr, known[m])), src, f'{m}, CYP736 called CYP750 or the reverse', EXP)
        w = [r for r in known[m] if Q(r)]
        put(f'{m}.Q.right', sum(r['ok'] for r in w), src, f'{m}, CYP736Q, right=1', EXP)
        put(f'{m}.Q.750', sum(r['family'] == 'CYP750' for r in w), src, f'{m}, CYP736Q called CYP750', EXP)
        put(f'{m}.Q.abs', sum(r['code'] == 'low_lwr' for r in w), src, f'{m}, CYP736Q, abstained', EXP)
        mer = lambda r: r['ok'] or pr(r)
        put(f'{m}.merged.macro', S.mean(pct(mer(r) for r in known[m] if r['order'] == o) for o in ORD), src, f'{m}, two families scored as one, mean of orders', EXP)
        put(f'{m}.merged.micro', pct(map(mer, known[m])), src, f'{m}, two families scored as one, pooled', EXP)
    for m in ('M3', 'M4'):
        mm = [pct((r['ok'] or pr(r)) for r in known[m] if r['order'] == o)-pct((r['ok'] or pr(r)) for r in known['M2'] if r['order'] == o) for o in ORD]
        for k, v in zip(('delta', 'lo', 'hi'), boot(mm)):
            put(f'{m}.mergeddiff.{k}', v, src, f'{m} minus M2, merged scoring, bootstrap over orders, {k}', EXP)
    put('750.n', len(v750 := [r for r in known['M2'] if r['truth'] == 'CYP750']), src, 'truth CYP750', DAT)
    put('750.Pinales.n', sum(r['order'] == 'Pinales' for r in v750), src, 'truth CYP750, Pinales', DAT)
    put('Q.n', sum(map(Q, known['M2'])), src, 'truth CYP736, subfamily CYP736Q', DAT)
    put('M2.pair.pct', 100*facts['M2.pair'][0]/facts['M2.wrong'][0], src, 'M2.pair / M2.wrong', EXP)
    wr = [r for r in known['M2'] if not r['ok']]
    for o in ('Pinales', 'Cupressales'):
        put(f'M2.750wrong.{o}', sum(pr(r) and r['order'] == o and r['truth'] == 'CYP750' for r in wr), src, f'M2, CYP750 called CYP736, {o}', EXP)
    put('M2.750wrong.sum', sum(pr(r) and r['truth'] == 'CYP750' for r in wr), src, 'M2, CYP750 called CYP736', EXP)
    assert all(rec[r['best']]['subfamily'] == 'CYP736Q' for r in wr if pr(r) and r['truth'] == 'CYP750')
    assert not any(rec[i]['subfamily'] == 'CYP750A' for i in ids('order_Pinales.ref.ids'))
    assert not any(rec[i]['subfamily'] == 'CYP736Q' for i in ids('order_Ginkgoales.ref.ids'))
    put('M2.other', sum(not pr(r) for r in wr), src, 'M2 wrong calls outside the pair', EXP)
    put('M2.otherfam', len({r['truth'] for r in wr if not pr(r)}), src, 'distinct true families of those', EXP)
    put('M4.pairabs', sum(r['truth'] in PAIR and r['code'] == 'low_lwr' for r in k6), src, 'M4 abstained, truth CYP736 or CYP750', EXP)
    put('pair.idmin', min(float(r['identity']) for r in wr if pr(r)), src, 'M2 pair errors, min identity', EXP)
    put('pair.idmax', max(float(r['identity']) for r in wr if pr(r)), src, 'M2 pair errors, max identity', EXP)
    g = C.defaultdict(list)
    for r in rd('figures/fig4c.tsv'):
        g[r['query_group'], r['target_group']].append(float(r['identity_to_best_hit']))
    for k, p in {'id.Q.750': ('736Q', 'other 750'), 'id.Q.736': ('736Q', 'other 736'), 'id.750A.Q': ('750A', '736Q'), 'id.750A.750': ('750A', 'other 750')}.items():
        put(k, S.median(g[p]), 'figures/fig4c.tsv', f'median, {p[0]} to {p[1]}', EXP)
    A = (R/'results/local_trees/analysis.txt').read_text()
    s1, s2 = A.split('== S2 model')[0], A.split('== S2 model')[1]
    for s, t in (('S1', s1), ('S2', s2)):
        for k, lab in (('Q750', r'Q\+750'), ('750', '750')):
            for j, u in ((1, 'alrt'), (2, 'uf')):
                grab(f'{s}.{k}.{u}', t, rf'\n   {lab}: n=\d+ clade SH-aLRT ([\d.]+) UFBoot ([\d.]+)', 'results/local_trees/analysis.txt', EXP, j)
    for r in rd('results/local_trees/A_topology_tests.tsv'):
        if r['topology'][0] == 'H' and (r['set'] == 'pre-specified' or r['topology'].endswith('s')):
            put(f'AU.{r["scheme"]}.{r["topology"]}', r['p_AU'], 'results/local_trees/A_topology_tests.tsv', f'{r["scheme"]} {r["set"]} {r["topology"]}', EXP)
        elif r['topology'] == 'H1':
            put(f'AU.{r["scheme"]}.H1f', r['p_AU'], 'results/local_trees/A_topology_tests.tsv', f'{r["scheme"]} {r["set"]} H1', EXP)
    put('AU.S1.H2m', 1e7*facts['AU.S1.H2'][0], 'results/local_trees/A_topology_tests.tsv', 'S1 pre-specified H2, p x 1e7', EXP)
    put('AU.S2.H2m', 1e5*facts['AU.S2.H2'][0], 'results/local_trees/A_topology_tests.tsv', 'S2 pre-specified H2, p x 1e5', EXP)
    tx = rd('figures/fig4b.tsv')
    put('tax.all', len(tx), 'figures/fig4b.tsv', 'tips', EXP)
    put('tax.750', sum(r['family'] == 'CYP750' for r in tx), 'figures/fig4b.tsv', 'family CYP750', EXP)
    put('tax.736other', sum(r['family'] == 'CYP736' and r['subfamily'] != 'CYP736Q' for r in tx), 'figures/fig4b.tsv', 'CYP736 without 736Q', EXP)
    put('tax.out', sum(r['family'] not in PAIR for r in tx), 'figures/fig4b.tsv', 'outgroup', EXP)
    for k, f in (('736gym', lambda r: r['group'] == '736_gym'), ('736ang', lambda r: r['group'] == '736_ang'), ('dbt', lambda r: r['group'] == 'unreliable'),
                 ('736dbt', lambda r: r['group'] == 'unreliable' and r['family'] == 'CYP736'), ('outdbt', lambda r: r['group'] == 'unreliable' and r['family'] == 'CYP71')):
        put('tax.'+k, sum(map(f, tx)), 'figures/fig4b.tsv', 'group or unreliable label: '+k, EXP)
    ok = [r for r in tx if r['group'] != 'unreliable']
    put('tax.outok', sum(r['group'] == 'outgroup' for r in ok), 'figures/fig4b.tsv', 'outgroup without unreliable labels', EXP)
    put('tax.71ok', sum(r['family'] == 'CYP71' for r in ok), 'figures/fig4b.tsv', 'CYP71 without unreliable labels', EXP)
    put('tax.fg', sum(r['subfamily'] in ('CYP736F', 'CYP736G') for r in ok), 'figures/fig4b.tsv', 'CYP736F and CYP736G', EXP)
    c = {r['query'] for r in rd('figures/fig4c.tsv') if r['query_group'] == 'other 736'}
    gk = {r['id'] for r in ok if r['group'] == '736_gym' and r['species'].startswith('Ginkgo')}
    assert c == {r['id'] for r in ok if r['group'] == '736_gym'}-gk
    put('c.other', len(c), 'figures/fig4c.tsv', 'queries of group other 736', EXP)
    put('c.ginkgo', len(gk), 'figures/fig4b.tsv', '736_gym from Ginkgo', EXP)
    unreliable(rec, strict)
    strict_tree(rec, el, strict, tx)
    reference_files(rec, strict)

    # when to trust a call
    lo = [r for r in by['M2'] if float(r['gap']) < .2]
    hi = [r for r in by['M2'] if float(r['gap']) >= .2]
    put('gap.hi.known', sum(r['known'] == '1' for r in hi), src, 'M2 gap >= 0.2, known', EXP)
    put('gap.hi.absent', sum(r['known'] == '0' for r in hi), src, 'M2 gap >= 0.2, family absent', EXP)
    put('gap.hi.wrong', sum(r['known'] == '1' and not r['ok'] for r in hi), src, 'of those, wrong', EXP)
    put('gap.hi.n', len(hi), src, 'M2 gap >= 0.2', EXP)
    put('gap.hi.pct', 100*len(hi)/len(by['M2']), src, 'share of all main queries', EXP)
    put('gap.lo.n', len(lo), src, 'M2 gap < 0.2', EXP)
    put('gap.lo.bad', sum(not r['ok'] for r in lo), src, 'M2 gap < 0.2, not correct', EXP)
    put('gap.lo.pct', pct(not r['ok'] for r in lo), src, 'share', EXP)
    G = {f: rd(f'{FO}/gold_{f}/calls.tsv') for f in ('marchantia', 'wheat', 'maize', 'citrus', 'marchantia_order', 'wheat_order', 'maize_order', 'aesculus', 'conyza_bonariensis')}
    gs = f'{FO}/gold_*/calls.tsv'
    g4 = [r for f in ('marchantia', 'wheat', 'maize', 'citrus') for r in G[f] if r['method'] == 'M2' and r['input'] == 'full' and float(r['gap'] or 0) >= .2]
    put('gap.gold.n', len(g4), gs, 'marchantia, wheat, maize, citrus; M2 full, gap >= 0.2', EXP)
    put('gap.gold.wrong', sum(r['known'] == '1' and r['right'] != '1' for r in g4), gs, 'of those, known and wrong', EXP)
    put('gap.gold.absent', sum(r['known'] == '0' for r in g4), gs, 'of those, family absent', EXP)
    put('gap.gold.wrongM', sum(r['known'] == '1' and r['right'] != '1' and r['fold'] == 'gold_marchantia' for r in g4), gs, 'of the wrong ones, Marchantia', EXP)
    wo = [r for r in G['wheat_order'] if r['method'] == 'M2' and r['input'] == 'full' and r['known'] == '0']
    assert C.Counter((r['truth'], r['family']) for r in wo).keys() == {('CYP99', 'CYP71'), ('CYP723', 'CYP89')}
    put('wo.absent', len(wo), gs, 'wheat, order removed, known=0', EXP)
    put('wo.99', sum(r['truth'] == 'CYP99' for r in wo), gs, 'CYP99 called CYP71', EXP)
    put('wo.723', sum(r['truth'] == 'CYP723' for r in wo), gs, 'CYP723 called CYP89', EXP)
    put('wo.99hi', sum(r['truth'] == 'CYP99' and float(r['gap']) >= .2 for r in wo), gs, 'CYP99 called CYP71 with gap >= 0.2', EXP)
    put('id40.absent', sum(r['known'] == '0' and r['code'] == 'below40' for r in by['M2_40']), src, 'M2_40 withheld, absent', PRE)
    put('id40.lost', facts['M2.hits'][0]-facts['M2_40.hits'][0], src, 'M2 hits minus M2_40 hits', PRE)
    for f, rows in G.items():
        for m in ('M2', 'M3', 'M4'):
            for inp in ('full', 'start', 'mid', 'end'):
                v = [r['right'] == '1' for r in rows if r['method'] == m and r['input'] == inp and r['known'] == '1']
                if v:
                    put(f'{f}.{m}.{inp}', pct(v), gs, f'gold_{f}, {m}, {inp}, known: right=1', PRE)
        for m in ('M1', 'M2'):
            v = [r for r in rows if r['method'] == m and r['input'] == 'full']
            put(f'{f}.{m}.all', pct(r['right'] == '1' for r in v), gs, f'gold_{f}, {m}, full, all queries: right=1', PRE)
            if m == 'M1':
                bad = [r for r in v if r['right'] != '1']
                put(f'{f}.M1.bad', len(bad), gs, f'gold_{f}, M1, full: right=0', EXP)
                put(f'{f}.M1.gone', sum(r['own_known'] != '1' for r in bad), gs, f'gold_{f}, M1, full: right=0 and no Arabidopsis record of the family', EXP)
                put(f'{f}.M1.credited', pct(r['right'] == '1' or r['truth'] in lostfam for r in v), gs, f'gold_{f}, M1, full, credited with CYP711, 718, 720, 721', EXP)
    put('march.frag.n', sum(r['method'] == 'M2' and r['input'] == 'start' and r['known'] == '1' for r in G['marchantia']), gs, 'Marchantia start fragments, known', DAT)
    for f in 'gymnosperm fern liverwort lycophyte moss hornwort'.split():
        rows = [r for r in rd(f'{FO}/group_{f}/calls.tsv') if r['input'] == 'full']
        gsrc = f'{FO}/group_{f}/calls.tsv'
        v = [r for r in rows if r['method'] == 'M2']
        put(f'grp.{f}.n', len(v), gsrc, 'queries', DAT)
        put(f'grp.{f}.K', sum(r['known'] == '1' for r in v), gsrc, 'known queries', DAT)
        for m in ('M2', 'M3', 'M4'):
            put(f'grp.{f}.{m}', pct(r['right'] == '1' for r in rows if r['method'] == m and r['known'] == '1'), gsrc, f'{m} known', PRE)

    # sensitivity: broad reference
    W = [r for o in ORD for r in rd(f'{FO}/order_{o}.all/calls.tsv') if r['input'] == 'full' and r['known'] == '1']
    wf = {m: [pct(r['right'] == '1' for r in W if r['method'] == m and r['fold'] in (f'order_{o}', f'order_{o}.all')) for o in ORD] for m in ('M2', 'M3', 'M4')}
    for m in wf:
        put(f'broad.{m}', S.mean(wf[m]), f'{FO}/order_*.all/calls.tsv', f'{m} known, mean of orders', PRE)
    for m in ('M3', 'M4'):
        for k, v in zip(('delta', 'lo', 'hi'), boot([a-b for a, b in zip(wf[m], wf['M2'])])):
            put(f'broad.{m}M2.{k}', v, f'{FO}/order_*.all/calls.tsv', f'{m} minus M2, bootstrap over orders, {k}', EXP)
    cb = {(r['method'], r['query'], r['truth'], r['family']) for o in ORD for r in rd(f'{FO}/order_{o}.all/calls.tsv') if r['input'] == 'full' and r['clan_right'] != '1' and r['method'] in ('M2', 'M3', 'M4')}
    assert cb == {('M2', 'H5_2292', 'CYP885', 'CYP701'), ('M4', 'H5_2292', 'CYP885', 'CYP701')}
    put('broad.clanwrong', len({q for _, q, _, _ in cb}), f'{FO}/order_*.all/calls.tsv', 'queries with clan_right=0 in M2, M3 or M4', PRE)
    extra(rec, strict, dev, by, known, G, fig, src, gs, A, B)
    # two label sources within Cupressales
    for s, k in (('Hansen_gymnosperm', 'H'), ('Liao', 'L')):
        for m in ('M2', 'M3', 'M4'):
            v = [r['ok'] for r in known[m] if r['order'] == 'Cupressales' and rec[r['query']]['source'] == s]
            put(f'src.{k}.{m}', pct(v), src, f'Cupressales, source {s}, {m}', EXP)
        put(f'src.{k}.n', len(v), src, f'Cupressales, source {s}, n', DAT)
    for r in rd('figures/table_resources.tsv'):
        put(f'time.{r["method"]}', float(r['total_s'])/60, 'figures/table_resources.tsv', f'{r["method"]} total_s / 60', PRE)
        put(f'mem.{r["method"]}', float(r['peak_MiB_single_process']), 'figures/table_resources.tsv', f'{r["method"]} peak_MiB', PRE)


def unreliable(rec, strict):
    """The Fang 2024 records labelled Picea glauca. Table made by not_runnable/local_trees/check_fang.py."""
    src, T = 'results/local_trees/fang_picea_check.tsv', rd('results/local_trees/fang_picea_check.tsv')
    ids = {r['id'] for r in T}
    assert ids == {i for i, r in rec.items() if i.startswith('Fang_') and r['species'] == 'Picea glauca'} and not ids & set(strict)
    assert not any(i.startswith('Fang_') for i in strict)
    assert not ids & set().union(*(p.read_text().split() for p in (R/'data/splits').glob('*.query.ids')))
    assert not any(r['best'] in ids for o in ORD for r in rd(f'{FO}/order_{o}.all/calls.tsv'))
    put('dbt.n', len(T), src, 'rows', DAT)
    put('dbt.fang', sum(i.startswith('Fang_') for i in rec), 'data/named_records/records.tsv', 'ids starting with Fang_', DAT)


def reference_files(rec, strict):
    """The strict-reference sequences released in reference/, and M2 with them (post hoc). Tables made by methods/reference_files/."""
    D = 'results/reference_files'
    src, copies = f'{D}/open_copies.tsv', {r['id']: r for r in rd(f'{D}/open_copies.tsv')}
    assert copies.keys() == set(strict)
    gone = {i for i, r in copies.items() if r['status'] != 'open_exact'}
    left = {r['id'] for r in rd(f'{D}/still_missing.tsv')}
    assert left < gone
    group = C.Counter(rec[i]['taxon_group'] for i in gone)
    fam = {i: rec[i]['family'] for i in copies}
    lost = set(fam.values())-{f for i, f in fam.items() if i not in gone}
    assert set(fam.values()) == {f for i, f in fam.items() if i not in left}
    put('rf.public', len(copies)-len(gone), src, 'status open_exact', DAT)
    put('rf.absent', len(gone), src, 'other status', DAT)
    for g in ('gymnosperm', 'angiosperm', 'fern', 'lycophyte'):
        put(f'rf.gone.{g}', group.pop(g), src, f'other status, {g}', DAT)
    assert group.keys() == {'moss', 'hornwort'}
    put('rf.gone.mosshorn', sum(group.values()), src, 'other status, moss or hornwort', DAT)
    put('rf.fam', len(set(fam.values())), src, 'families of the strict reference', DAT)
    put('rf.lostfam', len(lost), src, 'families without a record of status open_exact', DAT)
    put('rf.lostfern', sum({rec[i]['taxon_group'] for i in copies if fam[i] == f} == {'fern'} for f in lost), src, 'of those, only in ferns', DAT)
    put('rf.translated', sum(r['database'] == 'GenBank nucleotide' for r in copies.values()), src, 'database GenBank nucleotide', DAT)
    put('rf.uniparc', sum(r['database'] == 'UniParc' and i not in gone for i, r in copies.items()), src, 'database UniParc', DAT)
    put('rf.othertaxon', sum('another species or TaxID' in r['detail'] and i not in gone for i, r in copies.items()), src, 'copy is filed under another species or TaxID', DAT)
    put('rf.angio.species', len({rec[i]['species'] for i in copies if i not in gone and rec[i]['taxon_group'] == 'angiosperm'}), src, 'angiosperm species, status open_exact', DAT)
    unlinked = {i for i in gone if rec[i]['source_url'] in ('https://drnelson.uthsc.edu/arabidopsis/', 'https://drnelson.uthsc.edu/rice/')}
    assert left < unlinked
    put('rf.unlinked', len(unlinked), src, 'other status, from the two Homepage files without a known address', DAT)
    put('rf.older', len(unlinked-left), src, 'of those, not in still_missing.tsv', DAT)
    put('rf.left', len(left), f'{D}/still_missing.tsv', 'rows', DAT)
    put('rf.fetched', len(gone)-len(left), src, 'other status, not in still_missing.tsv', DAT)
    for k, s in (('ath', 'Arabidopsis thaliana'), ('osa', 'Oryza sativa')):
        put(f'rf.left.{k}', sum(rec[i]['species'] == s for i in left), f'{D}/still_missing.tsv', s, DAT)
    src = f'{D}/calls.tsv'
    for arm in ('full', 'public', 'completed'):
        v = [r for r in rd(src) if r['arm'] == arm and r['fold'].startswith('order_')]
        ok = {o: [r['right'] == '1' for r in v if r['fold'] == f'order_{o}'] for o in ORD}
        assert sum(map(len, ok.values())) == len(v) == facts['n.main'][0]
        put(f'rf.{arm}.hits', sum(map(sum, ok.values())), src, f'M2, reference {arm}: right=1', EXP)
        put(f'rf.{arm}.macro', S.mean(map(pct, ok.values())), src, f'M2, reference {arm}: mean of orders', EXP)
        put(f'rf.{arm}.micro', pct(x for o in ok.values() for x in o), src, f'M2, reference {arm}: pooled', EXP)
        fern = ok['Polypodiales'], ok['Salviniales']
        put(f'rf.{arm}.fern', S.mean(map(pct, fern)), src, f'M2, reference {arm}: Polypodiales and Salviniales, mean of orders', EXP)
        put(f'rf.{arm}.ginkgo', pct(ok['Ginkgoales']), src, f'M2, reference {arm}: Ginkgoales', EXP)
        out = gone if arm == 'public' else left if arm == 'completed' else set()
        have = {o: {fam[i] for i in (R/f'data/splits/order_{o}.ref.ids').read_text().split() if i not in out} for o in ORD}
        known = {r['query']: r['truth'] in have[r['fold'][6:]] for r in v}
        put(f'rf.{arm}.gone', sum(not k for k in known.values()), src, f'M2, reference {arm}: family absent', EXP)
        put(f'rf.{arm}.wrong', sum(known[r['query']] and r['right'] != '1' for r in v), src, f'M2, reference {arm}: known and wrong', EXP)
    put('rf.ginkgo.n', len(ok['Ginkgoales']), src, 'Ginkgoales queries', DAT)
    put('rf.fern.n', sum(map(len, fern)), src, 'fern queries', DAT)


def strict_tree(rec, el, strict, old):
    """The post hoc CYP736/CYP750 tree from the strict reference, and the Azolla records missing from the first selection."""
    src = 'results/local_trees/A_strict_taxa.tsv'
    T = {r['id']: r['group'] for r in rd(src)}
    had, n = {r['id'] for r in old}, C.Counter(T.values())
    assert set(T) <= set(strict)
    for k, v in dict(all=len(T), gone=len(had-set(T)), new=len(set(T)-had), Q=n['736Q'], out=n['outgroup'], **{'750': n['750'], '736other': n['736_gym']+n['736_ang']}).items():
        put('st.'+k, v, src, k, EXP)
    for s in ('S1', 'S2'):
        f = f'results/local_trees/A_strict_{s}.treefile'
        nodes, top = evaluate.parse_newick((R/f).read_text())
        below = evaluate.leaf_sets(nodes, top)
        for k, groups in (('Q750', ('736Q', '750')), ('750', ('750',))):
            want = {i for i in T if T[i] in groups}
            label, = {nodes[i]['label'] for i, side in below.items() if nodes[i]['children'] and want in (set(side), set(T)-set(side))}
            for u, x in zip(('alrt', 'uf'), label.split('/')):
                put(f'st.{s}.{k}.{u}', x, f, f'support of the clade {"+".join(groups)}', EXP)
    f = 'results/local_trees/A_strict_topology_tests.tsv'
    for r in rd(f):
        if r['topology'][0] == 'H' and (r['set'] == 'pre-specified' or r['topology'].endswith('s')):
            put(f'st.AU.{r["scheme"]}.{r["topology"]}', r['p_AU'], f, f'{r["scheme"]} {r["set"]} {r["topology"]}', EXP)
    missed = [rec[r['id']] for r in el if r['failures'] == 'unresolved_taxon' and rec[r['id']]['species'] == 'Azolla fuliculoides']
    assert len(missed) == 107 and not any(r['family'] in PAIR for r in missed)
    src = 'data/named_records/eligibility.tsv'
    put('az.71', sum(r['clan'] == '71' for r in missed), src, 'Azolla records with the misspelt name, clan 71', EXP)
    put('az.981', sum(r['family'] == 'CYP981' for r in missed), src, 'of those, CYP981', EXP)


def extra(rec, strict, dev, by, known, G, fig, src, gs, A, B):
    """Records, agreement between methods, missing starts, fragments, large gaps, fine points of the trees."""
    # flow of records
    one = lambda s: fig[s]['n']
    for k, s in dict(devstrict='development_in_strict_reference', gshort='genome_survey_excluded_short', gname='genome_survey_excluded_name', giso='genome_survey_excluded_isoform').items():
        put('n.'+k, one(s), 'figures/fig1c.tsv', f'step={s}', DAT)
    assert facts['n.devstrict'][0] == len(dev & strict)
    put('n.goldexcluded', float(one('genome_survey_records'))-float(one('test_genome_wide')), 'figures/fig1c.tsv', 'genome_survey_records minus test_genome_wide', DAT)

    # M2 against M3, and the subfamily identity rule
    m3 = {(r['order'], r['query']): r['family'] for r in by['M3']}
    dis = [r for r in by['M2'] if r['family'] != m3[r['order'], r['query']]]
    agr = [r for r in by['M2'] if r['family'] == m3[r['order'], r['query']]]
    for k, v in (('dis', dis), ('agr', agr)):
        put(f'{k}.n', len(v), src, f'M2 and M3 {"differ" if k == "dis" else "agree"} on the family', EXP)
        put(f'{k}.wrong', sum(not r['ok'] for r in v), src, 'of those, M2 not correct', EXP)
        put(f'{k}.pct', pct(not r['ok'] for r in v), src, 'share', EXP)
    wr = [r for r in known['M2'] if not r['ok']]
    put('wrong.ge55', sum(float(r['identity']) >= 55 for r in wr), src, 'M2 wrong, known, identity >= 55', EXP)
    put('id40.wrong', sum(r['known'] == '1' and r['code'] == 'below40' for r in by['M2_40'])-facts['id40.lost'][0], src, 'M2_40 withheld, known, minus correct calls lost', PRE)
    sub = [r for r in by['M2'] if rec[r['best']]['subfamily'] != rec[r['query']]['subfamily']]
    assert sum(not r['ok'] for r in sub) == facts['lost.M2'][0]

    # initial methionine
    for k, want in (('noM', True), ('hasM', False)):
        for m in ('M2', 'M3', 'M4'):
            v = [r for r in known[m] if ('no_initial_M' in rec[r['query']]['flags']) == want]
            per = [[r['ok'] for r in v if r['order'] == o] for o in ORD]
            put(f'{k}.{m}.macro', S.mean(pct(x) for x in per if x), src, f'{m}, known, {k}: mean of orders', EXP)
            put(f'{k}.{m}.micro', pct(r['ok'] for r in v), src, f'{m}, known, {k}: pooled', EXP)
        put(f'{k}.known', len(v), src, f'known queries, {k}', EXP)
        put(f'{k}.orders', sum(map(bool, per)), src, f'orders with such queries, {k}', EXP)

    # calls scored as wrong only because no second family was hit
    ns, fam = 0, 0
    for d in sorted((R/FO).iterdir()):
        if d.is_dir():
            v = [r for r in rd(f'{FO}/{d.name}/calls.tsv') if r['code'] == 'no_second']
            ns += len(v)
            fam += sum(r['family'] == r['truth'] and r['clan'] == r['true_clan'] for r in v)
            assert not v or d.name.startswith('gold_') and all(r['method'] == 'M3' and r['input'] != 'full' for r in v)
    assert ns == fam
    put('nosecond.n', ns, f'{FO}/*/calls.tsv', 'code no_second (all M3 fragments, family and clan equal to the truth)', PRE)
    for f in ('marchantia', 'marchantia_order', 'wheat', 'wheat_order', 'maize', 'maize_order'):
        for inp in ('start', 'mid', 'end'):
            v = [r['right'] == '1' or r['code'] == 'no_second' and r['family'] == r['truth'] for r in G[f] if r['method'] == 'M3' and r['input'] == inp and r['known'] == '1']
            put(f'{f}.M3.{inp}.corr', pct(v), gs, f'gold_{f}, M3, {inp}, known: right=1 or no_second with the true family', EXP)
    put('nosecond.shift', max(v[0]-facts[k[:-5]][0] for k, v in facts.items() if k.endswith('.corr')), gs, 'largest change of an M3 fragment value when no_second is corrected', EXP)
    for f in ('marchantia_order', 'wheat_order', 'maize_order'):
        for inp in ('full', 'start'):
            put(f'{f}.{inp}.n', sum(r['method'] == 'M2' and r['input'] == inp and r['known'] == '1' for r in G[f]), gs, f'gold_{f}, {inp}, known queries', DAT)

    # wrong genome-wide calls with a large gap
    call = {(r['fold'], r['method'], r['query']): r for f in ('marchantia', 'wheat', 'maize', 'citrus') for r in G[f] if r['input'] == 'full'}
    hi = [r for (f, m, q), r in call.items() if m == 'M2' and r['right'] != '1' and float(r['gap'] or 0) >= .2]
    assert all(call[r['fold'], m, r['query']]['family'] == r['family'] for r in hi for m in ('M3', 'M4'))
    con = [r for r in hi if float(r['identity']) >= 70]
    assert {r['query'] for r in con} == {'Mp5g01150.1', 'Mp1g10110.1', 'Mp3g02700.1', 'Mp4g23680.1', 'Mp6g02020.1', 'Ciclev10000771m'}
    put('hi.n', len(hi), gs, 'marchantia, wheat, maize, citrus; M2 full, not correct, gap >= 0.2', EXP)
    put('con.n', len(con), gs, 'of those, identity >= 70 and M2, M3, M4 agree', EXP)
    put('con.M', sum(r['fold'] == 'gold_marchantia' for r in con), gs, 'of those, Marchantia', EXP)
    put('con.min', min(float(r['identity']) for r in con), gs, 'min identity', EXP)
    put('con.max', max(float(r['identity']) for r in con), gs, 'max identity', EXP)
    put('ordi.n', len(hi)-len(con), gs, 'the rest', EXP)
    put('ordi.min', min(float(r['identity']) for r in hi if r not in con), gs, 'min identity', EXP)
    put('ordi.max', max(float(r['identity']) for r in hi if r not in con), gs, 'max identity', EXP)
    assert rec['H5_1497']['name'] == 'CYP825A1' and rec['H5_1497']['species'] == 'Marchantia polymorpha'
    mp, ref = 'data/external_test/marchantia/sequences.fa', 'data/named_records/sequences.fa'
    if (R/mp).exists() and (R/ref).exists():  # the public copy has no sequences until they are rebuilt
        a, b = fasta(mp, 'Mp5g01150.1'), fasta(ref, 'H5_1497')
        put('con.same', 100*max(sum(x == y for x, y in zip(a[i:], b)) for i in range(len(a)-len(b)+1))/len(b), ref, 'Mp5g01150.1 against H5_1497, ungapped, percent of H5_1497', EXP)
        put('con.samelen', len(b), ref, 'length of H5_1497', EXP)

    # wheat without Poales
    w = [r for r in G['wheat_order'] if r['method'] == 'M2' and r['input'] == 'full']
    ok = [float(r['gap']) for r in w if r['right'] == '1']
    put('wo.right', len(ok), gs, 'wheat, order removed, correct', EXP)
    put('wo.righthi', sum(g >= .2 for g in ok), gs, 'of those, gap >= 0.2', EXP)
    put('wo.wrong', sum(r['known'] == '1' and r['right'] != '1' for r in w), gs, 'wheat, order removed, known and wrong', EXP)
    put('wo.right.med', S.median(ok), gs, 'median gap, correct calls', EXP)
    put('wo.99.med', S.median(float(r['gap']) for r in w if r['truth'] == 'CYP99'), gs, 'median gap, CYP99', EXP)
    risk = [r for r in rd('figures/fig5b.tsv') if r['evaluation'].startswith('Genome')]
    for s in ('gap', 'identity'):
        x = max((r for r in risk if r['score'] == s), key=lambda r: float(r['risk_equal_weight']))
        put(f'spike.{s}.n', x['accepted'], 'figures/fig5b.tsv', f'genome-wide, {s}: accepted at the highest equal-weight risk', EXP)
        put(f'spike.{s}.err', x['errors'], 'figures/fig5b.tsv', 'errors there', EXP)

    # CYP86 and the local tree
    un = [float(r['unlabelled_lwr']) for r in B if r['verdict'] == 'true paraphyly']
    put('B.low', sum(x < .99 for x in un), 'results/local_trees/B_queries.tsv', 'true paraphyly, unlabelled_lwr < 0.99', EXP)
    put('B.low.min', min(un), 'results/local_trees/B_queries.tsv', 'min unlabelled_lwr', EXP)
    put('B.low.max', max(x for x in un if x < .99), 'results/local_trees/B_queries.tsv', 'max of those below 0.99', EXP)
    X, E = rd('results/p450atlas_check/results.tsv'), 'results/p450atlas_check/results.tsv'
    no = [float(r['same_name_best_pid']) for r in X if r['hit100'] != '1']
    put('atlas.n', len(X), E, 'rows', DAT)
    put('atlas.agree', sum(r['family_vs_current'] == r['subfamily_vs_current'] == 'agree' for r in X), E, 'family and subfamily agree with the current name', DAT)
    put('atlas.hit100', sum(r['hit100'] == '1' for r in X), E, 'any hit with 100% identity', DAT)
    put('atlas.not100', len(no), E, 'no hit with 100% identity', DAT)
    put('atlas.min', min(no), E, 'those: lowest identity to the entry of the same name', DAT)
    put('atlas.max', max(no), E, 'those: highest identity to the entry of the same name', DAT)
    T = rd('results/local_trees/A_taxa.tsv')
    loose = [r for r in T if r['id'] not in strict]
    put('tax.loose', len(loose), 'results/local_trees/A_taxa.tsv', 'ids not in the strict reference', EXP)
    for k, g in (('736', ('736_gym', '736_ang', '736Q')), ('750', ('750',)), ('out', ('outgroup',))):
        put(f'tax.loose.{k}', sum(r['group'] in g for r in loose), 'results/local_trees/A_taxa.tsv', f'of those, group {k}', EXP)
    t2 = A.split('== S2 model')[1]
    m = re.search(r"\{'750': 127, '736Q': (\d+)\}, ([\d.]+), ([\d.]+)\)", t2)
    for k, x in zip(('n', 'alrt', 'uf'), m.groups()):
        put(f'S2.Q3.{k}', x, 'results/local_trees/analysis.txt', 'S2, supported split with all CYP750 and part of CYP736Q', EXP)
    L = {r['topology']: float(r['logL']) for r in rd('results/local_trees/A_topology_tests.tsv') if r['scheme'] == 'S2' and r['set'] == 'pre-specified'}
    put('S2.H1gain', L['H1']-L['ML'], 'results/local_trees/A_topology_tests.tsv', 'S2: logL of H1 minus logL of the unconstrained tree', EXP)
    fg = {r['id'] for r in T if r['subfamily'] in ('CYP736F', 'CYP736G')}
    for s in ('S1', 'S2'):
        nodes, top = evaluate.parse_newick((R/f'results/local_trees/A_{s}.treefile').read_text())
        k, clade = min(((k, v) for k, v in evaluate.leaf_sets(nodes, top).items() if fg < v), key=lambda x: len(x[1]))
        assert len(fg) == 3 and {r['family'] for r in T if r['id'] in clade-fg} == {'CYP71'}
        for u, x in zip('au', nodes[k]['label'].split('/')):
            put(f'gnet.{s}{u}', x, f'results/local_trees/A_{s}.treefile', 'support of the smallest clade with CYP736F, CYP736G and other sequences (all CYP71)', EXP)


def fasta(path, name):
    body = (R/path).read_text().split('>'+name)[1].split('\n', 1)[1].split('>')[0]
    return ''.join(body.split())


def num(s):
    return float(s.replace(',', '').replace('−', '-').replace('+', '').strip('%'))


def agrees(lit, val):
    d = len(lit.split('.')[1].strip('%')) if '.' in lit else 0
    return abs(num(lit)-val) <= .5*10**-d+1e-9


TAG = re.compile(r'\[\[([^|\]]+)\|([^\]]+)\]\]')


def render(path):
    out, rows, loc = [], [], ['', '']
    for line in Path(path).read_text().split('\n'):
        h = re.match(r'(#+) (.*)', line)
        if h:
            loc = [h[2], ''] if len(h[1]) <= 2 else [loc[0], h[2]]
        plain = TAG.sub(r'\1', line)
        out.append(plain)
        # sentence = text between sentence ends in the tagged line; tags protect their own decimals
        for sent in re.split(r'(?<=[.?!)])\s+(?=[A-Z(\[*])', line):
            for lit, key in TAG.findall(sent):
                rows.append([' / '.join(x for x in loc if x), TAG.sub(r'\1', sent).strip(), lit, key])
    DRAFT.write_text('\n'.join(out))
    with open(TSV, 'w') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(FIELDS)
        for a, b, lit, key in rows:
            v, src, algo, st = facts[key]
            w.writerow([a, b, lit, src, algo, st, key, f'{v:.6g}', 'ok' if agrees(lit, v) else 'MISMATCH'])


def untagged(path):
    """List numerals that carry no tag, outside Methods, headings, names, citations and figure numbers."""
    skip, sec = ('Methods', 'Background', 'References', 'Declarations', 'Additional files'), ''
    for line in Path(path).read_text().split('\n'):
        if re.match('# ', line):
            sec = line[2:]
        if sec in skip or line.startswith('#'):
            continue
        t = TAG.sub('#', line)
        t = re.sub(r'\[@[^]]*\]|CYP\w+|figures/\S+|(Figs?\.|Figure|Table|file) \d\w?|\bM\d\b|P450\w*|^\d\. ', '', t)
        for m in re.finditer(r'\d[\d.,]*', t):
            print('untagged', m[0], '|', t[max(0, m.start()-45):m.end()+30].strip())


def check():
    text = DRAFT.read_text() if DRAFT.exists() else None  # the public copy has the numbers but not the manuscript
    if text is None:
        print('manuscript/draft1.md not present: values are checked, sentences are not')
    bad = skipped = 0
    rows = rd('results/numbers.tsv')
    for r in rows:
        why = []
        if r['key'] in ('con.same', 'con.samelen') and r['key'] not in facts:
            skipped += 1
            print('SKIPPED', r['value'], r['key'], '(needs the rebuilt protein sequences)')
            continue
        if not agrees(r['value'], facts[r['key']][0]):
            why.append(f'recomputed {facts[r["key"]][0]:.6g}')
        if text is not None and r['sentence'] not in text:
            why.append('sentence not in draft1.md')
        if text is not None and r['value'] not in r['sentence']:
            why.append('value not in sentence')
        if why:
            bad += 1
            print('BAD', r['value'], r['key'], '; '.join(why), '|', r['sentence'][:120])
    print(f'{len(rows)} rows, {len(rows)-bad-skipped} agree with the source tables, {bad} do not'+(f', {skipped} skipped' if skipped else ''))
    return bad


def test():
    assert agrees('93.3', 93.27731) and not agrees('93.4', 93.27731)
    assert agrees('1,904', 1904) and agrees('−2.2', -2.1788) and not agrees('2.2', -2.1788)
    assert agrees('0.80', .8) and agrees('+1.8', 1.7762)
    print('test ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['test']:
        test()
        sys.exit()
    load()
    if a[:1] == ['dump']:
        for k, v in facts.items():
            print(k, f'{v[0]:.5g}', v[3][:3])
        sys.exit()
    if a[:1] == ['render']:
        render(a[1])
        untagged(a[1])
    sys.exit(bool(check()))
