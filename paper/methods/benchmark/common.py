"""Shared IO. Development input and isolated single-fold input use separate manifests."""
import csv
import hashlib
import resource
import sys
import time
from pathlib import Path

S = Path('data/splits')
W = Path('work/run')
D = W / 'dev'
OUT = Path('results/development')
SEED = 20261221
SPECIES = dict(zip('3218 88036 13333 4530 15368 4432 3702 3649 3694 4113'.split(),
                   'Ppa Smo Atr Osa Bdi Nnu Ath Cpa Ptr Stu'.split(), strict=True))
FIELDS = 'query family clan code best score second second_score evalue identity gap tie mode unlabelled'
OUTGROUPS = {'71': ('72', '86'), '72': ('71', '86'), **dict.fromkeys(('85','86','727'), ('71','72'))}


def rows(path: Path) -> list[dict]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def table(path: Path, fields: str, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w') as f:
        w = csv.DictWriter(f, fields.split(), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(data)


def ids(path: Path) -> list[str]:
    result = path.read_text().splitlines()
    if len(result) != len(set(result)) or '' in result:
        raise ValueError(path)
    return result


def checked(request: list[str], allowed: dict) -> None:
    if len(request) != len(set(request)) or not set(request) <= allowed.keys():
        raise ValueError('Duplicate or non-development ID')


def metadata() -> dict:
    if hashlib.sha256((D/'meta.tsv').read_bytes()).hexdigest() != '9759bd66f107c42c5dcdb6a9fe34870943c17867c2c3aea0947ed7eb8f241253':
        raise ValueError('Development metadata or offsets changed')
    meta = {x['id']: x for x in rows(D/'meta.tsv')}
    path = D/'development.fa'
    if path.is_symlink() or path.stat().st_size != sum(len(i)+3+int(x['length']) for i,x in meta.items()):
        raise ValueError('Unexpected development FASTA layout')
    if any(x['taxid'] not in SPECIES or x['eligible'] != '1' for x in meta.values()):
        raise ValueError('Not eligible development metadata')
    if sorted(meta) != ids(D/'development.ids'):
        raise ValueError('Development manifest mismatch')
    return meta


def load(request: list[str], meta: dict) -> dict:
    checked(request, meta)
    seq = {}
    with (D/'development.fa').open('rb', buffering=0) as f:
        for i in request:
            r = meta[i]
            if r['taxid'] not in SPECIES or r['eligible'] != '1':
                raise ValueError(i)
            f.seek(int(r['offset']))
            header = f'>{i}\n'.encode()
            if f.read(len(header)) != header:
                raise ValueError(i)
            b = f.read(int(r['length']))
            if hashlib.sha256(b).hexdigest() != r['sha256']:
                raise ValueError(i)
            seq[i] = b.decode()
    return seq


def fold(name: str, meta: dict) -> tuple[list, list]:
    if name not in SPECIES.values():
        raise ValueError(name)
    q, r = [ids(D/f'{name}.{part}.ids') for part in ('query','ref')]
    checked(q+r, meta)
    if set(q) != {i for i,x in meta.items() if SPECIES[x['taxid']] == name}:
        raise ValueError('Held-out species mismatch')
    held = set(q)
    hashes = {meta[i]['sha256'] for i in q}
    if set(r) != {i for i,x in meta.items() if i not in held and x['sha256'] not in hashes}:
        raise ValueError('Reference mismatch')
    return q, r


def fasta(path: Path, data: dict) -> None:
    with path.open('w') as f:
        for i,s in data.items():
            f.write(f'>{i}\n{s}\n')


def batch() -> tuple[str,dict,list,list,dict]:
    """Read the selected fold only, in the isolated run directory."""
    base = W/'batch'
    name = (base/'name').read_text().strip()
    if not name.replace('_','').replace('.','').isalnum() or name.startswith('.'):
        raise ValueError(name)
    q,r = (ids(base/f'{part}.ids') for part in ('query','ref'))
    meta = {x['id']:x for x in rows(base/'meta.tsv')}
    checked(q+r,meta)
    seq = {}
    with (base/'fold.fa').open('rb') as f:
        for i in q+r:
            if f.readline()!=f'>{i}\n'.encode():
                raise ValueError(i)
            b = f.readline().removesuffix(b'\n')
            if hashlib.sha256(b).hexdigest()!=meta[i]['sha256']:
                raise ValueError(i)
            seq[i] = b.decode()
        if f.read(1) or seq.keys()!=meta.keys():
            raise ValueError('Extra input')
    return name,meta,q,r,seq


def tree_ids(ref: list, meta: dict, clan: str) -> tuple[list, list]:
    ing = [i for i in ref if meta[i]['clan']==clan]
    out = []
    for c in OUTGROUPS.get(clan, ()):
        by = {}
        for i in ref:
            if meta[i]['clan']==c:
                by.setdefault(meta[i]['family'], []).append(i)
        out.extend(min(by[f]) for f in sorted(by, key=lambda f:(-len(by[f]),f))[:3])
    if len({meta[i]['family'] for i in ing}) < 2 or len(out)<2:
        return [], []
    return ing, out


def measure(path: Path, name: str, method: str, start: float) -> None:
    rss = max(resource.getrusage(w).ru_maxrss for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))
    table(path, 'fold method seconds peak_MiB', [dict(fold=name, method=method,
          seconds=round(time.monotonic()-start,3), peak_MiB=round(rss/(1048576 if sys.platform=='darwin' else 1024),2))])
