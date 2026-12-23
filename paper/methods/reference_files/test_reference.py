"""python3 methods/reference_files/test_reference.py      checks reference/ against data/named_records/ and rebuilds it for a byte comparison"""
import hashlib
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, 'methods/benchmark')
from common import rows  # noqa: E402

R = Path('../reference')


def fasta(name: str) -> dict:
    lines = (R/f'plant_cyp_{name}.fa').read_text().splitlines()
    heads = [h[1:].split(' ', 2) for h in lines[::2]]
    assert all(h.startswith('>') for h in lines[::2]) and len(lines) == 2*len(heads)
    assert len({h[0] for h in heads}) == len(heads), 'IDs not unique'
    assert all(re.fullmatch(r'[A-Za-z0-9_.-]{1,50}', h[0]) and re.fullmatch(r'CYP\w+', h[1]) and re.fullmatch(r'[A-Z][a-z]+ [a-z-]+', h[2]) for h in heads)
    return {h[0]: (h[1], h[2], s) for h, s in zip(heads, lines[1::2])}


f = {n: fasta(n) for n in ('all', 'angiosperm', 'gymnosperm', 'nonseed', 'representatives')}
t = {x['id']: x for x in rows(R/'reference.tsv')}
source = {x['id']: x for x in rows(Path('data/named_records/records.tsv'))}
unreliable = {x['id'] for x in rows(Path('results/local_trees/fang_picea_check.tsv'))}
gone = {x['id']: x for x in rows(R/'not_included.tsv')}
assert len(f['all']) == 3176 and f['all'].keys() == t.keys() and len(gone) == 1427 and not t.keys() & gone.keys()
parts = [f[n] for n in ('angiosperm', 'gymnosperm', 'nonseed')]
assert [len(p) for p in parts] == [1342, 799, 1035]
assert {k: v for p in parts for k, v in p.items()} == f['all'] and sum(map(len, parts)) == 3176
assert f['representatives'].items() <= f['all'].items()
assert len(f['representatives']) == len({(x['group'], x['family']) for x in t.values()}) == len({(t[i]['group'], t[i]['family']) for i in f['representatives']})
for i, (name, species, s) in f['all'].items():
    x = source[i]
    assert hashlib.sha256(s.encode()).hexdigest() == x['sha256'] == t[i]['sha256'], i
    assert name == x['name'] == t[i]['name'] and species == t[i]['species'] and len(s) == int(t[i]['length'])
assert sum(x['sequence_source'] == 'UniParc' for x in t.values()) == 196 and sum(x['sequence_source'] == 'GenBank nucleotide' for x in t.values()) == 63
assert not any(',' in x['name_source_url'] for x in t.values())
assert len(unreliable) == 124 and not unreliable & (t.keys() | gone.keys()) and not any(source[i]['source'] == 'Fang' for i in t | gone)
# The strict reference of the frozen splits: every order file is a subset, and together they give it back.
refs = [set(p.read_text().split()) for p in Path('data/splits').glob('order_*.ref.ids') if '.all.' not in p.name]
assert len(refs) == 11 and set.union(*refs) == t.keys() | gone.keys()
for x in t.values():
    assert x['reuse_status'] == 'open_exact' and x['sequence_accession'] and x['sequence_licence']
for i, x in gone.items():
    assert x['sha256'] == source[i]['sha256'] and x['reuse_status'] in ('near_match', 'unclear') and x['name_source_url'].startswith('https://')
    assert x['reuse_status'] == 'unclear' or x['closest_public_accession'] and x['closest_public_note'].startswith('not identical')
# None of the files of this work may hold a piece of a sequence that is not distributed.
lines = Path('data/named_records/sequences.fa').read_text().splitlines()
private = {h[1:]: s for h, s in zip(lines[::2], lines[1::2])}
public = ' '.join(v[2] for v in f['all'].values())
known = {public[k:k+40] for k in range(len(public)-39)}
pieces = {s[k:k+40] for i, s in private.items() if i in gone for k in range(len(s)-39)} - known
mine = [p for d in ('../reference', 'methods/reference_files', 'results/reference_files') for p in Path(d).iterdir() if p.is_file()]
for p in mine:
    for run in re.findall('[A-Z]{40,}', p.read_text()):
        assert not any(run[k:k+40] in pieces for k in range(len(run)-39)), p
with tempfile.TemporaryDirectory() as d:
    subprocess.run([sys.executable, '-B', '../reference/complete.py', '--fasta', 'data/named_records/sequences.fa', '--out', d], check=True, stdout=subprocess.DEVNULL)
    done = Path(d, 'plant_cyp_all.fa').read_text().splitlines()
    assert {h[1:].split()[0]: s for h, s in zip(done[::2], done[1::2])} == {i: private[i] for i in t | gone}
    assert {x['id']: x['family'] for x in rows(Path(d, 'reference.tsv'))} == {i: source[i]['family'] for i in t | gone}
with tempfile.TemporaryDirectory() as d:
    subprocess.run([sys.executable, '-B', 'methods/reference_files/build.py', d], check=True)
    names = {p.name for p in R.iterdir() if p.is_file()}
    assert names == {p.name for p in Path(d).iterdir()}
    for n in names:
        assert (R/n).read_bytes() == (Path(d)/n).read_bytes(), n
print('OK: counts, disjoint parts, SHA-256, unique IDs, 0 records with an unreliable species label, nothing undistributed, completion, rebuild identical')
