"""Check the 124 records labelled Picea glauca in Table S5 of Fang 2024; writes results/local_trees/fang_picea_check.tsv. Local search only.
python3 not_runnable/local_trees/check_fang.py      from the top folder
Ginseng proteins: UniProt, 22 December 2026, query (organism_name:"Panax ginseng") AND (protein_name:P450 OR gene:CYP* OR family:"cytochrome P450")"""
import csv
import subprocess as sp
import sys
import tempfile
from pathlib import Path

sys.path[:0] = ['methods/benchmark', 'methods']
import helpers
import make_splits as ms

GINSENG, OUT = Path('work/local_trees_strict/ginseng/uniprot_ginseng_p450.fa'), Path('results/local_trees/fang_picea_check.tsv')
m = ms.read_meta()
fang = [i for i, x in m.items() if i.startswith('Fang_') and x['species'] == 'Picea glauca']
seq = helpers.read_fa('data/named_records/sequences.fa')
info, rest = dict(m), {i: s for i, s in seq.items() if i not in fang}
for c in ('wheat', 'maize'):
    with open(f'data/external_test/{c}/records.tsv') as f:
        info.update({r['id']: r for r in csv.DictReader(f, delimiter='\t')})
    rest.update(helpers.read_fa(f'data/external_test/{c}/sequences.fa'))


def best(db):
    """Hit with the highest bit score of each query: {query: (bit score, hit, identity)}."""
    with tempfile.TemporaryDirectory() as t:
        helpers.write_fa({i: seq[i] for i in fang}, Path(t)/'q.fa')
        helpers.write_fa(db, Path(t)/'d.fa')
        sp.run(['makeblastdb', '-in', 'd.fa', '-dbtype', 'prot', '-out', 'd'], cwd=t, check=True, capture_output=True)
        out = sp.run(['blastp', '-query', 'q.fa', '-db', 'd', '-max_hsps', '1', '-max_target_seqs', '9000', '-num_threads', '8',
                      '-outfmt', '6 qseqid sseqid bitscore pident'], cwd=t, check=True, capture_output=True, text=True).stdout
    b = {}
    for line in out.splitlines():
        q, s, x, p = line.split('\t')
        b[q] = max(b.get(q, (0, '', 0)), (float(x), s, float(p)))
    return b


any_, gym = best(rest), best({i: s for i, s in rest.items() if info[i]['taxon_group'] == 'gymnosperm'})
gin = best({k.split('|')[1] if '|' in k else k: v for k, v in helpers.read_fa(GINSENG).items()})
assert len(fang) == 124
with open(OUT, 'w') as f:
    f.write('id\tname_in_source\tbest_hit\tbest_hit_name\tbest_hit_species\tbest_hit_group\tidentity\tidentity_to_best_gymnosperm\tbest_ginseng_uniprot\tidentity_ginseng\n')
    for i in fang:
        _, s, p = any_[i]
        r, (_, acc, pg) = info[s], gin.get(i, (0, '', ''))
        f.write('\t'.join(map(str, (i, m[i]['source_name'], s, r['name'], r['species'], r['taxon_group'], p, gym[i][2], acc, pg)))+'\n')
