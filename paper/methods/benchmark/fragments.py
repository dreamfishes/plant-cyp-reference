"""Select PF00067 GA envelopes once. Reuse the same coordinates for all methods."""
import subprocess
from pathlib import Path

from common import D, W, ids, load, metadata, rows, table


def starts(a: int,b: int) -> dict:
    if b-a+1<110:
        return {}
    return dict(start=a,mid=(a+b-109)//2,end=b-109)


def queries(names: list, m: dict, fragments: bool=True) -> dict:
    seq = load(names,m)
    if not fragments:
        return seq
    return add_fragments(seq)


def add_fragments(seq: dict) -> dict:
    coords = {x['id']:x for x in rows(W/'routes/domains.tsv')}
    result = seq.copy()
    for i,s in seq.items():
        x = coords[i]
        for tag in ('start','mid','end'):
            if x[tag]:
                a = int(x[tag])-1
                if not 0<=a<=len(s)-110:
                    raise ValueError(i)
                result[i+'__'+tag] = s[a:a+110]
    return result


def main() -> None:
    m = metadata()
    names = ids(D/'development.ids')
    seq = load(names,m)
    domains(seq,D/'development.fa')


def domains(seq: dict, source: Path) -> None:
    dom = W/'domains.tbl'
    subprocess.run(['hmmsearch','--cut_ga','--cpu','4','--noali','--domtblout',dom,
                    'data/raw/PF00067.hmm',source],check=True,stdout=subprocess.DEVNULL)
    hits = {}
    for line in dom.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        x = line.split()
        key = float(x[12]),int(x[19]),int(x[20])
        if x[0] not in hits or key<hits[x[0]]:
            hits[x[0]] = key
    data = []
    for i in seq:
        if i not in hits:
            data.append(dict(id=i,status='no_domain'))
            continue
        e,a,b = hits[i]
        if not 1<=a<=b<=len(seq[i]):
            raise ValueError(i)
        pos = starts(a,b)
        data.append(dict(id=i,status='ok' if pos else 'short',ievalue=e,a=a,b=b,**pos))
    table(W/'routes/domains.tsv','id status ievalue a b start mid end',data)


if __name__=='__main__':
    main()
