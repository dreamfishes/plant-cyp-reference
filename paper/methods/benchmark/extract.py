"""Single ingress for the frozen v2 two-line FASTA. Never scan or index sequence bodies."""
from collections.abc import Iterator
import hashlib
import os
import shutil
from pathlib import Path

from common import D, S, SPECIES, checked, ids, table, rows
from make_splits import BASE, read_meta


def extract(path: Path, m: dict, request: list[str], dest: Path) -> None:
    allowed = {i:x for i,x in m.items() if x['taxid'] in SPECIES and x['eligible']=='1'}
    checked(request, allowed)
    if set(request) != allowed.keys():
        raise ValueError('Incomplete development list')
    with (dest/'development.fa').open('wb') as out:
        for i,b in selected(path,m,request):
            m[i]['offset'] = out.tell()
            out.write(f'>{i}\n'.encode()+b+b'\n')
    fields = 'id taxid eligible family clan length sha256 offset'
    table(dest/'meta.tsv',fields,({k:m[i][k] for k in fields.split()} for i in request))


def selected(path: Path, m: dict, request: list[str]) -> Iterator[tuple[str,bytes]]:
    checked(request,m)
    wanted = set(request)
    # build_ref_v2.freeze emits records.tsv order via helpers.write_fa, one line per protein.
    spans = {}
    pos = 0
    for i,x in m.items():
        header = f'>{i}\n'.encode('ascii')
        n = int(x['length'])
        if i in wanted:
            spans[i] = pos,header,n
        pos += len(header)+n+1
    if path.is_symlink() or path.stat().st_size != pos:
        raise ValueError('Unexpected FASTA layout')
    with path.open('rb',buffering=0) as f:
        for i in request:
            offset,h,n = spans[i]
            if os.pread(f.fileno(), len(h), offset)!=h:
                raise ValueError('Incorrect header '+i)
            b = os.pread(f.fileno(), n, offset+len(h))
            if len(b)!=n or hashlib.sha256(b).hexdigest()!=m[i]['sha256']:
                raise ValueError('Sequence mismatch '+i)
            yield i,b


def main() -> None:
    if hashlib.sha256((BASE/'records.tsv').read_bytes()).hexdigest() != '962541fd4ad283e3337cba77322e866cdba89496787d6f170d4b518630928b44':
        raise ValueError('Re-audit v2 offsets before accepting a new snapshot')
    if hashlib.sha256((S/'development.ids').read_bytes()).hexdigest() != '724f72eaf7664a351c64c5e331eba5230bcdce26ab2e7e06c9d11d78f178f7c7':
        raise ValueError('Development membership changed')
    D.mkdir(parents=True,exist_ok=True)
    extract(BASE/'sequences.fa',read_meta(),ids(S/'development.ids'),D)
    for name in ['development']+[f'{sp}.{p}' for sp in SPECIES.values() for p in ('query','ref')]:
        shutil.copyfile(S/(name+'.ids'),D/(name+'.ids'))
    (D/'max71').write_text(str(max(int(x['tree71']) for x in rows(S/'counts.tsv') if x['fold'] not in SPECIES.values())))


if __name__=='__main__':
    main()
