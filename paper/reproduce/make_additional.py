"""Build additional_files/ (Additional files 1-6). No protein sequences are written.

uv run --with openpyxl python reproduce/make_additional.py     (project root, about 1 min)
Reads data/, results/, figures/ and protocol/ only. Stops if a count differs from the reported one or a cell looks like a protein.
"""
import collections as C
import csv
import hashlib
import re
import statistics as S
import sys
import zipfile
from pathlib import Path

from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font

R = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(R/'methods/benchmark'), str(R/'methods')]
import os
os.chdir(R)
import make_splits as ms
import numbering

OUT = R/'additional_files'
FO = R/'results/test_run/folds'
PROTEIN = re.compile(r'[ACDEFGHIKLMNPQRSTVWYX]{40,}')
DOUBT = lambda i, sp: i.startswith('Fang_') and sp == 'Picea glauca'   # the 124 records with an unreliable species label
LOCAL = re.compile(r'/(?:Users|home)/|\d+\.\d+\.\d+\.\d+:|192\.168')


def rd(p):
    if str(p).startswith('results/test_run/'):
        return numbering.table(R/p)
    with open(R/p) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def cell(v):
    if isinstance(v, str):
        assert not PROTEIN.search(v) and not LOCAL.search(v), v[:80]
        if re.fullmatch(r'-?\d+(\.\d+)?(e-?\d+)?', v):
            return float(v) if re.search(r'[.e]', v) else int(v)
    return v


def book(name, sheets):
    wb = Workbook(write_only=True)
    for title, head, rows in sheets:
        ws = wb.create_sheet(title)
        ws.freeze_panes = 'A2'
        top = []
        for h in head:
            c = WriteOnlyCell(ws, h)
            c.font = Font(bold=True, name='Times New Roman')
            top.append(c)
        ws.append(top)
        n = 0
        for r in rows:
            assert len(r) == len(head), (title, r)
            ws.append([cell(x) for x in r])
            n += 1
        print(name, title, n)
    wb.save(OUT/name)


def pack(name, items):
    with zipfile.ZipFile(OUT/name, 'w', zipfile.ZIP_DEFLATED) as z:
        for arc, text in items:
            assert not PROTEIN.search(text) and not LOCAL.search(text), arc
            z.writestr(zipfile.ZipInfo(arc, (2026, 12, 22, 0, 0, 0)), text)
    print(name, len(items), 'files')


# ---------------------------------------------------------------- 1 records
def records():
    m = ms.read_meta()
    el = {i for i, x in m.items() if x['eligible'] == '1'}
    dev = {i for i in el if m[i]['taxid'] in ms.SPECIES}
    strict = ms.clean(el, m)
    comp = set((R/'data/splits/compilation.ids').read_text().split())
    main_ = set().union(*(set(p.read_text().split()) for p in (R/'data/splits').glob('order_*.query.ids') if '.all.' not in p.name))
    raw = {r['id']: r for r in rd('data/named_records/eligibility.tsv')}
    out = []
    for i, x in m.items():
        role = 'development' if i in dev else 'test' if i in comp else 'reference only' if i in strict else ''
        why = ''
        if i not in el:
            why = 'not eligible: '+raw[i]['failures']
        elif i not in strict:
            f = sorted(ms.EXCLUDE & set(x['flags'].split(',')))
            why = 'broad reference only: '+('ambiguous_1kp_taxon' if x['ambiguous'] == '1' else ', '.join(f) or 'same species and name as a longer record')
        out.append([i, x['species'], x['taxid'], x['order'], x['taxon_group'], x['name'], x['source_name'], x['family'], x['subfamily'], x['clan'], x['length'],
                    x['sha256'], x['source'], x['source_record'], x['source_url'], x['source_date'], x['download_date'], x['accession'], x['gene_id'], x['flags'],
                    int(i in el), int(i in strict), role, int(i in main_), why, int(DOUBT(i, x['species']))])
    assert sum(r[-1] for r in out) == 124 and not any(r[-1] and (i in strict or i in main_) for r in out for i in r[:1])
    assert (len(out), len(el), len(strict), len(dev), len(comp), len(main_)) == (6221, 5547, 4603, 2163, 2441, 2034)
    head = 'id species taxid order major_group name name_in_source family subfamily clan length sha256 source source_record source_url source_date download_date accession gene_id flags eligible_broad_reference strict_reference role main_test_query reason_excluded species_label_unreliable'.split()
    gold = ms.gold_records(m)
    g, why = [], C.Counter()
    for t in ms.rows(ms.GOLD):
        for x in ms.rows(ms.EXT/t['code']/'records.tsv'):
            r = '' if x['id'] in gold else 'shorter than 400 aa' if int(x['length']) < 400 else 'no complete member name' if not ms.FULL.fullmatch(x['name']) else 'gene represented by a longer protein'
            why[r] += 1
            g.append([x['id'], x['species'], t['tier'], x['name'], x['source_name'], x['family'], x['subfamily'], x['clan'], x['length'], x['sha256'], x['gene_id'],
                      x['assembly_version'], x['source_url'], x['download_date'], x['flags'], int(x['id'] in gold), r])
    assert sorted(why.values()) == [4, 48, 170, 2442]
    like = rd('results/local_trees/fang_picea_check.tsv')
    for r in like:
        r['possible_origin_identity_at_least_96'] = 'Triticum aestivum' if r['best_hit_species'] == 'Triticum aestivum' and float(r['identity']) >= 96 else 'Panax ginseng' if float(r['identity_ginseng'] or 0) >= 96 else ''
    assert C.Counter(r['possible_origin_identity_at_least_96'] for r in like) == {'Triticum aestivum': 19, 'Panax ginseng': 16, '': 89}
    book('Additional_file_1_records.xlsx', [
        ('compiled records', head, out),
        ('unreliable species labels', list(like[0]), [list(r.values()) for r in like]),
        ('genome survey records', 'id species naming_grade name name_in_source family subfamily clan length sha256 gene_id assembly_version name_source_url download_date flags test_query reason_excluded'.split(), g),
        ('protein set sources', ['species', 'protein set', 'database', 'url', 'download_date'], [
            ['Triticum aestivum', 'TGACv1', 'Ensembl Plants release 32', 'https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-32/fasta/triticum_aestivum/pep/Triticum_aestivum.TGACv1.pep.all.fa.gz', '2026-12-20'],
            ['Zea mays', 'AGPv4', 'Ensembl Plants release 36', 'https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-36/fasta/zea_mays/pep/Zea_mays.AGPv4.pep.all.fa.gz', '2026-12-20'],
            ['Marchantia polymorpha', 'MpTak1 v5.1 revision 1', 'MarpolBase', 'https://marchantia.info/download/tak1v5.1/MpTak1v5.1_r1.protein.fasta', '2026-12-20'],
            ['Citrus clementina', 'v1.0', 'Citrus Genome Database', 'https://www.citrusgenomedb.org/citrus_downloads/Citrus_clementina/C.clementina_JGI_v1.0_genome/annotation/Cclementina_182_v1.0.protein.fa', '2026-12-20'],
            ['Aesculus chinensis', 'version not confirmed', 'Plant Genome Duplication Database', 'https://plantgenome.uga.edu/genome/Aesch/download/pep', '2026-12-20'],
            ['Conyza bonariensis', 'version not confirmed', 'Plant Genome Duplication Database', 'https://plantgenome.uga.edu/genome/EbonIWGC/download/pep', '2026-12-20']])])


# ---------------------------------------------------------------- 3 results, 4 calls
def results():
    calls = {}
    for d in sorted(FO.iterdir()):
        if d.is_dir():
            calls[d.name] = rd(f'results/test_run/folds/{d.name}/calls.tsv')
    split = lambda f: ('broad' if f.endswith('.all') else 'strict', f.removesuffix('.all'))
    acc, ns = [], []
    pct = lambda a, b: round(100*a/b, 2) if b else ''
    for f, rows in calls.items():
        ref, name = split(f)
        g = C.defaultdict(list)
        for r in rows:
            g[r['input'], r['method']].append(r)
            if r['code'] == 'no_second':
                ns.append([name, ref, r['input'], r['method'], r['parent'], r['truth'], r['family'], r['best'], r['score'], int(r['family'] == r['truth'] and r['clan'] == r['true_clan'])])
        for (inp, me), v in g.items():
            k = [r for r in v if r['known'] == '1']
            h = sum(r['right'] == '1' for r in k)
            x = sum(r['right'] != '1' and r['code'] == 'no_second' and r['family'] == r['truth'] for r in k)
            ab = sum(r['code'] in ('low_lwr', 'below40') for r in k)
            acc.append([name, ref, inp, me, len(v), len(k), h, pct(h, len(k)), pct(h, len(v)), pct(sum(r['clan_right'] == '1' for r in v), len(v)), len(k)-h-ab-x, ab, x, pct(h+x, len(k))])
    assert len(ns) == 40 and all(r[-1] == 1 for r in ns)
    agg = [[ref]+[r[c] for c in 'method input metric n hits micro macro species_equal'.split()] for ref, p in (('strict', 'orders.tsv'), ('broad', 'orders.all.tsv')) for r in rd('results/test_run/'+p)]
    gab = [[ref]+[r[c] for c in 'method input metric n hits micro macro species_equal'.split()] for ref, p in (('strict', 'gold_AB.tsv'), ('broad', 'gold_AB.all.tsv')) for r in rd('results/test_run/'+p)]
    bo = [['known families' if r['metric'] == 'known' else 'all queries', f"{r['method']} minus {r['baseline']}", r['folds'], *(round(100*float(r[k]), 2) for k in ('delta', 'lo', 'hi')), r['verdict']] for r in rd('results/test_run/bootstrap.tsv')]
    c = rd('results/test_run/coverage_bootstrap.tsv')[0]
    bo.append(['coverage control', 'M2, all species minus one species', c['folds'], *(round(100*float(c[k]), 2) for k in ('delta', 'lo', 'hi')), c['verdict']])
    cor = [a for a in acc if a[1] == 'strict' and a[3] == 'M3' and a[0] in ('gold_marchantia', 'gold_marchantia_order', 'gold_wheat', 'gold_wheat_order', 'gold_maize', 'gold_maize_order')]
    hi = []
    for f in ('marchantia', 'wheat', 'maize', 'citrus'):
        by = {(r['method'], r['query']): r for r in calls['gold_'+f] if r['input'] == 'full'}
        for (me, q), r in by.items():
            if me == 'M2' and r['right'] != '1' and float(r['gap'] or 0) >= .2:
                conflict = float(r['identity']) >= 70
                assert by['M3', q]['family'] == by['M4', q]['family'] == r['family']
                hi.append([q, f, NAME[q], NAME[r['best']], SPECIES[r['best']], r['best'], round(float(r['identity']), 1), round(float(r['gap']), 3), r['known'], 'the two sources give different names' if conflict else 'ordinary wrong call'])
    assert C.Counter(r[-1] for r in hi) == {'the two sources give different names': 6, 'ordinary wrong call': 3}
    fig = lambda n: (lambda x: ('fig'+n, list(x[0]), [list(r.values()) for r in x]))(rd(f'figures/fig{n}.tsv'))
    book('Additional_file_3_results.xlsx', [
        ('notes', ['sheet', 'content'], [
            ['by split', 'One row per split, reference, input and method. Strict = main reference; broad = all eligible records. gold_* = genome-wide species, _order = its whole order removed. gold_aesculus and gold_conyza_bonariensis have protein sets whose version could not be confirmed; gold_citrus has naming grade C.'],
            ['by split', 'known = family present in the reference of the split. correct = official score. no_second = right family, but scored as not correct because no second family was hit. corrected = official plus no_second.'],
            ['by split', 'abstained = below 0.8 placement weight (M4) or below 40% identity (M2_40).'],
            ['by split', 'The broad reference holds 124 records labelled Picea glauca whose species label is unreliable (Additional file 1). They were the M2 best hit for no query in the 11 main-test splits, but for many wheat and maize queries. The broad values of the genome-wide species should be read with this in mind.'],
            ['main test averages', 'micro = pooled; macro = mean of orders; species_equal = each species counted equally. Values are fractions.'],
            ['prespecified differences', 'Percentage points with 95% bootstrap intervals over 11 orders.'],
            ['no_second calls', 'The 40 calls, all M3 fragments.'],
            ['large-gap differences', 'Full-length M2 calls with a score gap of at least 0.2 that differ from the published name; M3 and M4 gave the same family as M2 for each.'],
            ['P450Atlas check', '50 development sequences submitted to P450Atlas 1.3.1. m2_family and m2_identity are from the development run with the query species removed. In the hit list, the last number pair is identical residues / subject length.'],
            ['fig...', 'Values behind Figs. 2, 3 and 5.']]),
        ('by split', 'split reference input method queries known correct_known pct_known pct_all_queries pct_clan_all wrong abstained no_second corrected_pct_known'.split(), acc),
        ('main test averages', 'reference method input metric n hits micro macro species_equal'.split(), agg),
        ('genome-wide A+B averages', 'reference method input metric n hits micro macro species_equal'.split(), gab),
        ('prespecified differences', 'queries comparison orders difference lower upper class'.split(), bo),
        ('no_second calls', 'split reference fragment method query true_family called_family profile score family_and_clan_right'.split(), sorted(ns)),
        ('Fig 3d M3 corrected', ['split', 'input', 'known', 'correct (official)', 'official %', 'no_second', 'corrected %'], [[a[0], a[2], a[5], a[6], a[7], a[12], a[13]] for a in cor]),
        ('large-gap differences', 'query species_set published_name best_hit_name best_hit_species best_hit identity gap known note'.split(), hi),
        ('P450Atlas check', list(rd('results/p450atlas_check/results.tsv')[0]), [list(r.values()) for r in rd('results/p450atlas_check/results.tsv')]),
        *[fig(n) for n in ('2a', '2b', '2c', '2d', '3a', '3b', '3c', '3d', '5a', '5b', '5c')]])
    head = 'split reference input method query published_name true_family true_clan family_in_reference called_family called_clan correct clan_correct code best_hit_or_family score second_family second_score identity score_gap unlabelled_weight'.split()
    keep = 'known family clan right clan_right code best score second second_score identity gap unlabelled'.split()
    num = lambda v: f'{float(v):.5g}' if re.fullmatch(r'-?\d*\.\d{5,}(e-?\d+)?', v) else v

    def body(pick):
        for f, rows in calls.items():
            ref, name = split(f)
            if pick(f):
                for r in rows:
                    yield [name, ref, r['input'], r['method'], r['parent'], NAME[r['parent']], r['truth'], r['true_clan']]+[num(r[k]) for k in keep]
    book('Additional_file_4_calls.xlsx', [
        ('orders', head, body(lambda f: f.startswith('order_') and not f.endswith('.all'))),
        ('major groups', head, body(lambda f: f.startswith('group_') and not f.endswith('.all'))),
        ('genome-wide species', head, body(lambda f: f.startswith('gold_') and not f.endswith('.all'))),
        ('broad reference', head, body(lambda f: f.endswith('.all')))])


# ---------------------------------------------------------------- 2, 5, 6
DEV = """date\tsplit\tevent\tconsequence
2026-12-21 18:34 +08:00\tgroup_moss (run 1)\tThe network connection to the workstation was lost while M4 was being started. M1, M2 and M3 had finished; no scored output existed.\tThe folder was archived and the split was run again.
2026-12-21 18:34 +08:00\tgroup_moss (run 2)\tThe check before the run failed for the same reason. No method was run.\tRun again after the network was back.
2026-12-21 20:09 +08:00\tgroup_lycophyte (run 1)\tThe connection was lost while the M4 output was being fetched. No scored output existed.\tThe folder was archived and the split was run again from the start through the frozen entry point.
2026-12-21 20:37 +08:00\tgroup_moss (run 3), group_lycophyte (run 2)\tBoth finished without tool errors (905 and 420 calls).\tNo split that had been scored was run again. 63 splits in total.
"""
README6 = """Local trees for CYP736/CYP750 and CYP86. All analyses are exploratory; they were done after the test results were known.
Sequence alignments are not included because they contain sequences that we do not redistribute. They can be rebuilt from the identifiers in taxa.tsv.

CYP736_CYP750/tree_S1.treefile, tree_S2.treefile   IQ-TREE trees; branch labels are SH-aLRT/UFBoot
CYP736_CYP750/taxa.tsv                             identifiers, names, species and group of the 304 sequences (group and taxon_group: unreliable, see below)
CYP736_CYP750/outgroup_families.tsv                the six outgroup families and the median best bit score
CYP736_CYP750/topology_tests.tsv                   log-likelihoods and p values of all constrained trees
CYP736_CYP750_strict/                              the same files for the tree built from the strict reference only (289 sequences)
CYP86/tree_*.treefile                              full tree searches for clan 86 in four held-out orders
CYP86/queries.tsv, monophyly.tsv                   the 24 CYP86 abstentions of M4 and their classification

Scheme S1: MAFFT L-INS-i, columns with at least 90% gaps removed (559 columns), Q.PLANT+R8.
Scheme S2: hmmalign to PF00067, match columns with less than 50% gaps (447 columns), JTT+R8.
@STRICT@

Six sequences (three CYP736A, three CYP71) come from records whose species label, Picea glauca, is unreliable; see Methods and
Additional file 1. They are marked 736_unreliable and outgroup_unreliable in taxa.tsv. In the 304-sequence tree they had been treated as
gymnosperm: the three CYP736A were on the CYP736Q side of the H2 constraint. They are not in the strict tree.

Rules of interpretation, written before the trees were made (translated from the project notes)
A branch is supported if UFBoot >= 95 and SH-aLRT >= 80. A result counts only if both schemes agree.
Row 1  a supported branch holds exactly all CYP736Q and all CYP750: CYP736Q is closer to CYP750, and the names do not match the tree
Row 2  a supported branch holds all CYP736Q and at least one other gymnosperm CYP736, and no CYP750
Row 3  a supported branch holds exactly all CYP750 and all other CYP736: CYP736Q is outside both
Row 4  none of these, or the schemes fall in different rows: not resolved
Outcome: row 1 in both schemes, for both sets of sequences. A hypothesis was excluded by the AU test if p < 0.05.

Constrained clades
H1   CYP736Q + CYP750                          H2   CYP736Q + other gymnosperm CYP736
H2b  CYP736Q + all other CYP736                H3   CYP750 + all CYP736 except CYP736Q
Post hoc, three Gnetales CYP736F/G left free: H1, H2s (also the three CYP736A with an unreliable label left free), H2bs, H3s

Strict tree (post hoc). It was made after the first tree had been seen, from sequences of the strict reference only. Its rules were written
before it was built: everything as above, the outgroup chosen again by the same rule, H2s with only CYP736F/G left free (the three with an
unreliable label are not in the set). Any of these counted as a disagreement with the first tree:
1. not row 1 in both schemes; 2. H1 excluded in either scheme; 3. H3 excluded in both schemes.
Outcome: point 3 applies. p values of the AU test, S1 / S2:
@AU@
The first tree remains the main result. Whether CYP736Q branched off before CYP750 and the other CYP736 is unresolved.
In the first tree the outgroup was chosen from a table that lacked 107 eligible Azolla records with a misspelt species name. None is
CYP736 or CYP750, and choosing again with them gives the same 32 outgroup sequences.

CYP86 classification of an abstained query (rules written before the full searches)
true paraphyly   in the full tree, a supported branch holds all the intruding sequences and only part of CYP86
fast-tree error  in the full tree, a supported branch holds all CYP86 and none of the intruders
unresolved       all other cases, including queries on the root branch of the clan
"""


def au_table():
    p = {(s, r['scheme'], r['topology']): float(r['p_AU']) for s in ('A', 'A_strict') for r in rd(f'results/local_trees/{s}_topology_tests.tsv')
         if r['set'] == 'pre-specified' or r['topology'].endswith('s')}
    row = lambda h, s: ' / '.join(f"{p[s, k, h]:.3g}" for k in ('S1', 'S2'))
    return '\n'.join([f"{'':6}{'304 sequences':24}289 sequences"]+[f"{h:6}{row(h, 'A'):24}{row(h, 'A_strict')}" for h in ('H1', 'H2', 'H2b', 'H3', 'H2s', 'H2bs', 'H3s')])


def tree_taxa(p):
    """taxa.tsv with the unreliable species labels marked; the source file keeps the grouping used for the constraints."""
    t = rd(p)
    for r in t:
        if DOUBT(r['id'], r['species']):
            r['group'], r['taxon_group'] = {'736_gym': '736_unreliable'}.get(r['group'], r['group']+'_unreliable'), 'unreliable'
    return ''.join('\t'.join(r)+'\n' for r in [list(t[0])]+[list(r.values()) for r in t])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    global NAME, SPECIES
    m = ms.read_meta()
    x = m | ms.gold_records(m)
    NAME, SPECIES = {i: r['name'] for i, r in x.items()}, {i: r['species'] for i, r in x.items()}
    records()
    results()
    frozen = next(r['sha256'] for r in rd('protocol/freeze_v3.tsv') if r['path'].endswith('/protocol_v3.md'))
    p = R/'protocol/protocol_v3.md'
    assert hashlib.sha256(p.read_bytes()).hexdigest() == frozen
    pack('Additional_file_2_protocol.zip', [
        ('README.txt', 'protocol_v3.md is the frozen protocol, unchanged and in its original language (Chinese). Its SHA-256 is listed in frozen_files.tsv.\nIt numbers the methods differently from the paper: method_numbers.tsv gives both numbers.\nfrozen_files.tsv lists every frozen file with its SHA-256. tool_versions.tsv lists the tool versions.\ndeviations.tsv is an English summary of the log of deviations.\n'),
        ('protocol_v3.md', p.read_text()), ('method_numbers.tsv', numbering.TABLE), ('frozen_files.tsv', (R/'protocol/freeze_v3.tsv').read_text()),
        ('tool_versions.tsv', (R/'protocol/tools_v3.tsv').read_text()), ('deviations.tsv', DEV)])
    t = rd('figures/table_resources.tsv')
    book('Additional_file_5_resources.xlsx', [('resources', list(t[0]), [[v.replace(' (5090)', '') for v in r.values()] for r in t])])
    e = R/'results/local_trees'
    model = {r['scheme']: r['model'] for r in rd('results/local_trees/A_strict_topology_tests.tsv')}
    pack('Additional_file_6_trees.zip', [('README.txt', README6.replace('@AU@', au_table()).replace('@STRICT@', f"Strict tree: S1 563 columns, {model['S1']}; S2 447 columns, {model['S2']}."))]
         + [(f'CYP736_CYP750/tree_{s}.treefile', (e/f'A_{s}.treefile').read_text()) for s in ('S1', 'S2')]
         + [(f'{d}/{n}.tsv', (e/f'{s}_{n}.tsv').read_text()) for d, s in (('CYP736_CYP750', 'A'), ('CYP736_CYP750_strict', 'A_strict')) for n in ('outgroup_families', 'topology_tests')]
         + [(f'{d}/taxa.tsv', tree_taxa(e/f'{s}_taxa.tsv')) for d, s in (('CYP736_CYP750', 'A'), ('CYP736_CYP750_strict', 'A_strict'))]
         + [(f'CYP736_CYP750_strict/tree_{s}.treefile', (e/f'A_strict_{s}.treefile').read_text()) for s in ('S1', 'S2')]
         + [(f'CYP86/tree_{o}.treefile', (e/f'B_{o}_full.treefile').read_text()) for o in ('Ginkgoales', 'Marchantiales', 'Pinales', 'Salviniales')]
         + [(f'CYP86/{n}.tsv', (e/f'B_{n}.tsv').read_text()) for n in ('queries', 'monophyly')])


if __name__ == '__main__':
    main()
