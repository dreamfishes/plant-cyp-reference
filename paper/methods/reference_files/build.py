"""Write ../reference/ (only sequences with a clear licence) from data/named_records/ and the two evidence tables in results/reference_files/. No network.

python3 methods/reference_files/build.py [output folder]      needs BLAST+ (for the representatives)
"""
import sys
from collections import Counter, defaultdict
from pathlib import Path

from pick import closeness, representatives
from strict import strict

from common import rows, table  # noqa: E402  (path set by strict)

HERE = Path(__file__).parent
EXP = Path('results/reference_files')
FILES = ('all', 'angiosperm', 'gymnosperm', 'nonseed', 'representatives')
PAGE = 'Cytochrome P450 Homepage (doi:10.1186/1479-7364-4-1-59)'
SOURCE = {'Hansen': 'Hansen et al. 2021, Supplemental Data 2 (doi:10.1016/j.molp.2021.06.028)', 'Nelson': PAGE,
          'Liao': 'Liao et al. 2017 (doi:10.3389/fpls.2017.01468)', 'Forman': 'Forman et al. 2022 (doi:10.1038/s41467-022-32879-9)',
          'CYP716': 'Miettinen et al. 2017 (doi:10.1038/ncomms14153)'}
FLAGS = {'no_initial_M': 'no initial methionine, may be incomplete', 'nonstd_residue': 'contains X', 'trace_assembly': 'assembled from sequence traces by the source',
         'length_outlier': 'unusual length', 'clan_conflict': 'sources disagree on the clan', 'repeated_accession': 'source gives the same identifier to more than one record'}
# Survey genes named in the paper: a close relative carries another family name in the reference.
RELATIVE = {'H5_2250': ('Mp1g10110.1', 'CYP762'), 'H5_1925': ('Mp3g02700.1', 'CYP830'), 'H5_359': ('Mp4g23680.1', 'CYP817'),
            'H5_1499': ('Mp5g01150.1', 'CYP826'), 'H5_1238': ('Mp6g02020.1', 'CYP766'), 'Ptr_CYP78A20': ('Ciclev10000771m', 'CYP79')}
KEYS = 'id name family subfamily clan species taxid group order length sha256 file'
NAMED = 'name_source name_source_url name_source_record name_source_identifier'
COLUMNS = f'{KEYS} representative {NAMED} reuse_status sequence_source sequence_accession sequence_licence sequence_detail name_conflict notes'
MISSING = f'{KEYS} {NAMED} reuse_status closest_public_accession closest_public_note name_conflict notes'

def page(x: dict) -> str:
    """Address of the source; for names taken from GenBank, that of the single record and not of the whole download."""
    return x['source_url'] if 'efetch' not in x['source_url'] else 'https://www.ncbi.nlm.nih.gov/nuccore/'+x['source_record'].split()[0]


def part(x: dict) -> str:
    return x['taxon_group'] if x['taxon_group'] in ('angiosperm', 'gymnosperm') else 'nonseed'


def main(out: Path) -> None:
    recs = strict()
    copies = {x['id']: x for x in rows(EXP/'open_copies.tsv')}
    if copies.keys() != recs.keys():
        raise SystemExit('results/reference_files/open_copies.tsv does not match the strict reference; run classify_copies.py')
    public = [i for i in recs if copies[i]['status'] in ('open_exact', 'cc_by_source')]
    chosen = set(representatives(public, recs, closeness({i: recs[i] for i in public})))
    conflict = defaultdict(list)
    for x in rows(EXP/'names_differ.tsv'):
        conflict[x['id']].append(f'{x["other_name"]} for {x["other_id"]} in {x["other_source"].replace("_", " ")} '
                                 f'({x["identity"]}% identical over {x["aligned"]} residues, same species)')
    for i, (gene, fam) in RELATIVE.items():
        sp = 'Citrus clementina' if gene.startswith('Cic') else 'Marchantia polymorpha'
        conflict[i].append(f'close relative {gene} of {sp} is called {fam} in its genome survey')
    same = defaultdict(list)
    for i, x in recs.items():
        same[x['sha256']].append(i)
    far = {x['id']: x for x in rows(EXP/'closest.tsv')}
    data = []
    for i, x in recs.items():
        c = copies[i]
        twins = [j for j in same[x['sha256']] if j != i]
        for j in twins:
            if recs[j]['name'] != x['name']:
                conflict[i].append(f'{recs[j]["name"]} for the identical sequence {j}')
        species = x['species'].replace('fuliculoides', 'filiculoides')
        notes = [FLAGS[f] for f in x['flags'].split(',') if f in FLAGS]
        if species != x['species']:
            notes.append(f'species written {x["species"]} in the source')
        if x['alternative_names'].startswith('CYP'):
            notes.append(f'also called {x["alternative_names"]} in the source')
        if twins:
            notes.append('identical to ' + ', '.join(twins))
        data.append(dict(id=i, name=x['name'], family=x['family'], subfamily=x['subfamily'], clan=x['clan'], species=species, taxid=x['taxid'],
                         group=x['taxon_group'], order=x['order'], length=x['length'], sha256=x['sha256'], file=part(x), representative='yes' if i in chosen else 'no',
                         name_source=SOURCE[x['source'].split('_')[0]], name_source_url=page(x), name_source_record=x['source_record'],
                         name_source_identifier=x['accession'], reuse_status=c['status'],
                         sequence_source=c['database'] or SOURCE[x['source'].split('_')[0]], sequence_accession=c['accession'],
                         sequence_licence=c['licence'], sequence_detail=c['detail'],
                         closest_public_accession=far.get(i, c)['accession'],
                         closest_public_note=f'not identical, not the same sequence: {far.get(i, c)["detail"]}' if far.get(i, c)['accession'] else '',
                         name_conflict='; '.join(conflict[i]), notes='; '.join(notes)))
    whole, data = data, [x for x in data if x['id'] in set(public)]
    out.mkdir(parents=True, exist_ok=True)
    pick = lambda v, columns: [{k: x[k] for k in columns.split()} for x in v]
    table(out/'reference.tsv', COLUMNS, pick(data, COLUMNS))
    absent = [x for x in whole if x['reuse_status'] in ('near_match', 'unclear')]
    table(out/'not_included.tsv', MISSING, pick(absent, MISSING))
    (out/'complete.py').write_text(Path('../reference/complete.py').read_text())
    sets = {f: [x for x in data if f == 'all' or x['file'] == f or f == 'representatives' and x['representative'] == 'yes'] for f in FILES}
    for f, v in sets.items():
        (out/f'plant_cyp_{f}.fa').write_text(''.join(f'>{x["id"]} {x["name"]} {x["species"]}\n{recs[x["id"]]["seq"]}\n' for x in v))
    count = lambda v, k: len({x[k] for x in v})
    use = dict(all='Default. Naming genes of any land plant with blastp', angiosperm='Flowering plants only', gymnosperm='Gymnosperms only',
               nonseed='Ferns, lycophytes, mosses, liverworts and hornworts', representatives='Backbone for a tree: one sequence per family in each major plant group')
    sizes = '\n'.join(f'| `plant_cyp_{f}.fa` | {use[f]} | {len(v):,} | {count(v, "species")} | {count(v, "family")} |' for f, v in sets.items())
    groups = ('angiosperm', 'gymnosperm', 'fern', 'lycophyte', 'moss', 'liverwort', 'hornwort')
    short = {x['id'] for x in rows(EXP/'still_missing.tsv')}      # after complete.py was run with a network connection
    size = lambda v: f'{len(v):,} ({count(v, "family")})'
    reuse = '\n'.join(f'| {g} | ' + ' | '.join(size([x for x in v if x['group'] == g]) for v in (whole, data, [x for x in whole if x['id'] not in short])) + ' |'
                      for g in groups)
    lost = lambda k: ({x[k] for x in whole} - {x[k] for x in data})
    conflicts = sum(bool(x['name_conflict']) for x in data)
    text = (HERE/'README.template.md').read_text()
    for k, v in dict(NOFERN=str(len({x['family'] for x in whole if x['group'] == 'fern'} - {x['family'] for x in data if x['group'] == 'fern'})), SIZES=sizes, REUSE=reuse, CONFLICTS=str(conflicts), PUBLIC=f'{len(data):,}', ABSENT=f'{len(absent):,}', COMPLETED=f'{len(whole)-len(short):,}', SHORT=str(len(short)), NEAR=f'{sum(x["reuse_status"] == "near_match" for x in absent)}', UNCLEAR=f'{sum(x["reuse_status"] == "unclear" for x in absent)}',
                     LOSTFAM=', '.join(sorted(lost('family'), key=lambda f: int(f[3:]))), SHORTFAM=str(len({x['family'] for x in whole} - {x['family'] for x in whole if x['id'] not in short})),
                     LOST=f'{len(lost("family"))} families and {len(lost("subfamily"))} subfamilies').items():
        text = text.replace('{{'+k+'}}', v)
    (out/'README.md').write_text(text)

    if out == Path('../reference'):          # tables for the report
        table(EXP/'counts_by_group.tsv', 'group source full public open_exact cc_by_source near_match unclear',
              [dict(group=g, source=o, full=len(v), public=sum(x['reuse_status'] in ('open_exact', 'cc_by_source') for x in v),
                    **{k: sum(x['reuse_status'] == k for x in v) for k in ('open_exact', 'cc_by_source', 'near_match', 'unclear')})
               for g in groups for o in sorted({recs[x['id']]['source'] for x in whole if x['group'] == g})
               for v in [[x for x in whole if x['group'] == g and recs[x['id']]['source'] == o]]])
        for k in ('family', 'subfamily'):
            table(EXP/f'missing_{k}.tsv', f'{k} records Hansen Nelson other groups species ids', [
                dict([(k, f)], records=len(v), Hansen=o['Hansen'], Nelson=o['Nelson'], other=len(v)-o['Hansen']-o['Nelson'],
                     groups=','.join(sorted({x['group'] for x in v})), species=','.join(sorted({x['species'] for x in v})), ids=','.join(x['id'] for x in v))
                for f in sorted(lost(k), key=lambda f: (int(''.join(c for c in f[3:].split()[0] if c.isdigit())), f))
                for v in [[x for x in whole if x[k] == f]] for o in [Counter(recs[x['id']]['source'].split('_')[0] for x in v)]])


if __name__ == '__main__':
    main(Path(sys.argv[1] if sys.argv[1:] else '../reference'))
