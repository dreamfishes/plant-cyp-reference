"""Find a public copy of every strict-reference sequence among the files from find_public_copies.py. No network.

python3 not_runnable/reference_files/classify_copies.py      writes results/reference_files/open_copies.tsv, names_differ.tsv and open_sources.tsv
"""
import gzip
import hashlib
import json
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, 'methods/reference_files')
from strict import strict

from common import rows, table  # noqa: E402  (path set by strict)

W = Path('work/reference_files')
OUT = Path('results/reference_files')
CC_BY = {'Liao', 'Forman', 'CYP716'}
UNIPROT = 'UniProt CC BY 4.0'
INSDC = 'GenBank/ENA/DDBJ, no restrictions placed by the database'
LICENCE = {'UniProtKB/Swiss-Prot': UNIPROT, 'UniProtKB/TrEMBL': UNIPROT, 'UniProtKB/Swiss-Prot protein isoforms': UNIPROT,
           **dict.fromkeys(('EMBL', 'EMBLWGS', 'EMBL_CON', 'EMBL_TSA', 'EMBL_TPA'), INSDC),
           'RefSeq': 'NCBI RefSeq, no restrictions placed by the database', 'EnsemblPlants': 'Ensembl Plants, no restrictions placed by the database'}
RANK = {d: n for n, d in enumerate(LICENCE)}
CODE = {a+b+c: ('FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRR' 'IIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG')[16*i+4*j+k]
        for i, a in enumerate('TCAG') for j, b in enumerate('TCAG') for k, c in enumerate('TCAG')}


def read(path: Path):
    name, body = None, []
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as f:
        for line in f:
            if line[0] == '>':
                if name:
                    yield name, ''.join(body).rstrip('*').upper()
                name, body = line[1:].split()[0], []
            else:
                body.append(line.strip())
    yield name, ''.join(body).rstrip('*').upper()


def frames(dna: str):
    for s in (dna, dna[::-1].translate(str.maketrans('ACGT', 'TGCA'))):
        for k in range(3):
            yield ''.join(CODE.get(s[i:i+3], 'X') for i in range(k, len(s)-2, 3))


def differences(q: str, s: str, x: list) -> int:
    """Mismatches, gap positions and unaligned ends of either sequence."""
    qa, qb, sa, sb, n, length = map(int, x)
    return length-n + max(qa-1, sa-1) + max(len(q)-qb, len(s)-sb)


def near(recs: dict, pool: dict) -> dict:
    """Best same-species public sequence: containment, or at most 5 differences."""
    found = {}
    with tempfile.TemporaryDirectory() as t:
        d = Path(t)
        (d/'q.fa').write_text(''.join(f'>{i}\n{x["seq"]}\n' for i, x in recs.items()))
        names = list(pool)
        (d/'s.fa').write_text(''.join(f'>{n}\n{pool[k]}\n' for n, k in enumerate(names)))
        run = lambda *a: subprocess.run(a, cwd=d, check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
        run('makeblastdb', '-in', 's.fa', '-dbtype', 'prot', '-out', 'db')
        out = run('blastp', '-task', 'blastp-fast', '-query', 'q.fa', '-db', 'db', '-evalue', '1e-50', '-max_target_seqs', '100', '-max_hsps', '1',
                  '-seg', 'no', '-num_threads', '4', '-outfmt', '6 qseqid sseqid qstart qend sstart send nident length')
    for line in out.splitlines():
        i, n, *x = line.split()
        (taxid, name), q = names[int(n)], recs[i]['seq']
        s = pool[taxid, name]
        if taxid != recs[i]['taxid']:
            continue
        if q in s or s in q:
            v = (0, abs(len(q)-len(s)), name, f'{"contained in" if q in s else "contains"} {name} ({len(q)} and {len(s)} residues)')
        elif differences(q, s, x) <= 5:
            v = (1, differences(q, s, x), name, f'{differences(q, s, x)} residues differ from {name}')
        else:
            continue
        found[i] = min(v, found.get(i, v))
    return found


def main() -> None:
    recs = strict()
    want = {x['seq'] for x in recs.values()}
    hits = defaultdict(set)       # sequence -> (rank, not the same species, accession, database, licence, active)
    upi = {}
    for f in sorted((W/'uniparc').glob('*.json')):
        for x in json.loads(f.read_text())['results']:
            if x['sequence']['value'] in want:
                upi[x['sequence']['value']] = x['uniParcId']
    for f in (W/'uniprotkb').glob('*.tsv'):
        for x in rows(f):
            if x['Sequence'] in want:
                db = 'UniProtKB/Swiss-Prot' if x['Reviewed'] == 'reviewed' else 'UniProtKB/TrEMBL'
                hits[x['Sequence']].add((False, RANK[db], x['Organism (ID)'], x['Entry'], db, UNIPROT))
    done = set(hits)
    for s, u in upi.items():
        if s in done:
            continue
        for x in json.loads((W/'xref'/f'{u}.json').read_text())['results']:
            if x['database'] in LICENCE:
                acc = x['id'] + (f'.{x["version"]}' if x.get('version') and LICENCE[x['database']] != UNIPROT else '')
                taxid = str(x.get('organism', {}).get('taxonId', ''))
                hits[s].add((not x['active'], RANK[x['database']], taxid, acc, x['database'], LICENCE[x['database']]))
    pool = {}
    for f in sorted((W/'onekp').glob('*.gz')):
        for n, s in read(f):
            if s in want:
                hits[s].add((False, 90, n.split('-')[1], n, '1KP', '1KP, GigaDB 10.5524/100627, CC0 1.0'))
            if len(s) > 100:
                pool[f.name[:4], n] = s
    for f, doi in (('Gb.pep.fa', '10.5524/100209'), ('Ginkgo_biloba.HiC.protein.fasta', '10.5524/100613')):
        for n, s in read(W/'ginkgo'/f):
            pool['3311', n] = s
            if s in want:
                hits[s].add((False, 91, '3311', n, 'GigaDB Ginkgo', f'Ginkgo genome, GigaDB {doi}, CC0 1.0'))
    dna = {n: list(frames(s)) for n, s in read(W/'nuccore.fa')}
    for i, x in recs.items():
        if any(x['seq'] in p for p in dna.get(x['accession'], ())):
            hits[x['seq']].add((False, 92, x['taxid'], x['accession'], 'GenBank nucleotide', INSDC + ' (translation of the cited nucleotide record)'))
    for f in sorted((W/'taxon').glob('*.fa')):
        pool.update({(f.stem, n): s for n, s in read(f) if n})
    left = {i: x for i, x in recs.items() if x['seq'] not in hits}
    # A 1KP sample stands for its species only for records that cite that sample.
    codes = {x['accession'][:4] for x in left.values() if re.fullmatch(r'[A-Z]{4}-\d+', x['accession'])}
    taxa = {x['taxid'] for x in left.values()}
    close = {}
    for tag, part in (('taxon', {k: v for k, v in pool.items() if k[0] in taxa}), ('1KP', {k: v for k, v in pool.items() if k[0] in codes})):
        q = {i: x if tag == 'taxon' else dict(x, taxid=x['accession'][:4]) for i, x in left.items()}
        for i, v in near(q, part).items():
            close[i] = min(v, close.get(i, v))
    result = []
    for i, x in recs.items():
        r = dict(id=i, source=x['source'])
        if x['seq'] in hits:
            own = {x['taxid'], x['accession'][:4]}
            dead, _, taxid, acc, db, lic = min(hits[x['seq']], key=lambda h: (h[0], h[2] not in own, *h[1:]))
            u = upi.get(x['seq'], '')
            note = [f'UniParc {u}'] if u else []
            if dead:            # the sequence itself is still served by UniParc, a UniProt database
                note = [f'{acc} ({db}) has been removed or replaced']
                acc, db, lic = u, 'UniParc', UNIPROT
            if taxid and taxid not in own:
                note.append('copy is filed under another species or TaxID')
            r.update(status='open_exact', accession=acc, database=db, licence=lic, detail='; '.join(note))
        elif x['source'] in CC_BY:
            r.update(status='cc_by_source', licence='CC BY 4.0 article')
        elif i in close:
            r.update(status='near_match', accession=close[i][2], detail=close[i][3])
        else:
            r.update(status='unclear', detail='UniParc entry only in other databases' if x['seq'] in upi else '')
        result.append(r)
    table(OUT/'open_copies.tsv', 'id source status accession database licence detail', result)
    names_differ(recs)
    files = [f for d in ('onekp', 'ginkgo') for f in sorted((W/d).glob('*')) if f.suffix != '.xml'] + [W/'nuccore.fa']
    table(OUT/'open_sources.tsv', 'file bytes sha256', [dict(file=str(f.relative_to(W)), bytes=f.stat().st_size,
          sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in files])


def closest() -> None:
    """For Arabidopsis and rice records without any close public copy: the nearest one, however far, and pages that have the sequence."""
    recs, copies = strict(), rows(OUT/'open_copies.tsv')
    left = [x['id'] for x in copies if x['status'] == 'unclear' and x['source'] in ('Nelson_Ath', 'Nelson_Osa')]
    result = []
    for taxid in ('3702', '4530'):
        q = {i: recs[i]['seq'] for i in left if recs[i]['taxid'] == taxid}
        pool = dict(read(W/'taxon'/f'{taxid}.fa'))
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            for n, part in (('q', q), ('s', pool)):
                (d/n).write_text(''.join(f'>{i}\n{s}\n' for i, s in part.items()))
            run = lambda *a: subprocess.run(a, cwd=d, check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
            run('makeblastdb', '-in', 's', '-dbtype', 'prot', '-out', 'db')
            out = run('blastp', '-task', 'blastp-fast', '-query', 'q', '-db', 'db', '-evalue', '1e-50', '-max_target_seqs', '100', '-max_hsps', '1',
                      '-num_threads', '8', '-outfmt', '6 qseqid sseqid qstart qend sstart send nident length')
        best = {}
        for line in out.splitlines():
            i, n, *x = line.split()
            v = differences(q[i], pool[n], x), n, len(pool[n])
            best[i] = min(v, best.get(i, v))
        result += [dict(id=i, accession=n, detail=f'{v} residues differ from {n} ({len(q[i])} and {k} residues)') for i, (v, n, k) in sorted(best.items())]
    table(OUT/'closest.tsv', 'id accession detail', result)


def names_differ(recs: dict) -> None:
    """Same species, two sources, at least 97% identical over 80% of the shorter sequence, but another CYP name."""
    lines = Path('data/named_records/sequences.fa').read_text().splitlines()
    seq = {h[1:]: s for h, s in zip(lines[::2], lines[1::2], strict=True)}
    other = {x['id']: dict(x, seq=seq[x['id']]) for x in rows(Path('data/named_records/records.tsv'))}
    survey = Path('data/external_test/marchantia')
    lines = (survey/'sequences.fa').read_text().splitlines()
    seq = {h[1:].split()[0]: s for h, s in zip(lines[::2], lines[1::2], strict=True)}
    other.update({x['id']: dict(x, seq=seq[x['id']], source='Marchantia genome survey') for x in rows(survey/'records.tsv')})
    base = lambda n: re.sub(r'(?<=\d)(?:[a-z]|v\d+[a-z]?)$', '', n)
    src = lambda x: x['source'].split('_')[0]
    groups = defaultdict(dict)
    for i, x in other.items():
        groups[x['species']][i] = x
    result = []
    for sp, v in sorted(groups.items()):
        q = {i: x for i, x in v.items() if i in recs}
        if not q or len({src(x) for x in v.values()}) < 2:
            continue
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            for n, part in (('q', q), ('s', v)):
                (d/n).write_text(''.join(f'>{i}\n{x["seq"]}\n' for i, x in part.items()))
            run = lambda *a: subprocess.run(a, cwd=d, check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
            run('makeblastdb', '-in', 's', '-dbtype', 'prot', '-out', 'db')
            out = run('blastp', '-query', 'q', '-db', 'db', '-evalue', '1e-50', '-max_target_seqs', str(len(v)), '-max_hsps', '1',
                      '-num_threads', '4', '-outfmt', '6 qseqid sseqid nident length bitscore')
        best = {}
        for line in out.splitlines():
            i, j, n, length, bits = line.split()
            a, b = v[i], v[j]
            if src(a) != src(b):
                key = -float(bits), base(a['name']) != base(b['name']), j
                if (i, src(b)) not in best or key < best[i, src(b)][0]:
                    best[i, src(b)] = key, int(n), int(length)
        for (i, _), ((_, _, j), n, length) in sorted(best.items()):
            a, b = v[i], v[j]
            if n/length >= .97 and length >= .8*min(len(a['seq']), len(b['seq'])) and base(a['name']) != base(b['name']):
                result.append(dict(id=i, name=a['name'], source=a['source'], species=sp, other_id=j, other_name=b['name'], other_source=b['source'],
                                   identity=round(100*n/length, 1), aligned=length, level='family' if a['family'] != b['family'] else
                                   'subfamily' if a['subfamily'] != b['subfamily'] else 'number'))
    table(OUT/'names_differ.tsv', 'id name source species other_id other_name other_source identity aligned level', result)


if __name__ == '__main__':
    main()
    closest()
