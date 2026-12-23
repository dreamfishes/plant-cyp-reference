"""Mac stages: search, rank distinct families and emit complete call tables."""
import subprocess as sp
import sys
import time
from collections import defaultdict
from pathlib import Path

from common import batch, FIELDS, SPECIES, W, fasta, fold, load, measure, metadata, table
from fragments import add_fragments, queries


def rank(q: str, hits: list) -> dict:
    if not hits:
        return dict(query=q,code='no_hit')
    hits.sort()
    neg,e,best,f,c,pid = hits[0]
    second = next((h for h in hits if h[3]!=f),None)
    x = dict(query=q,best=best,score=-neg,evalue=e,identity=pid,
             tie=int(len(hits)>1 and hits[1][0]==neg),family=f,clan=c,code='ok')
    if second is None:
        x.update(code='no_second')
    else:
        x.update(second=second[3],second_score=-second[0])
        if pid!='' and neg<0:
            x['gap'] = (neg-second[0])/neg
    return x


def threshold(x: dict) -> dict:
    if x['code']=='ok' and x['identity']<40:
        return dict(x,code='below40',family='')
    return x.copy()


def search(d: Path, method: str, ref: dict, query: dict, meta: dict) -> list:
    if not ref:
        return [dict(query=q,code='empty_ref') for q in query]
    d.mkdir(parents=True,exist_ok=True)
    fasta(d/'q.fa',query)
    hits = defaultdict(list)
    with (d/'tools.log').open('w') as log:
        def run(*args: str, out=sp.DEVNULL) -> None:
            sp.run(args,cwd=d,check=True,stderr=log,stdout=out)

        try:
            if method=='M3':
                by = defaultdict(dict)
                for i,s in ref.items():
                    by[meta[i]['family']][i] = s
                clans = {f:meta[next(iter(v))]['clan'] for f,v in by.items()}
                with (d/'models.hmm').open('wb') as models:
                    for f,data in sorted(by.items()):
                        fasta(d/'family.fa',data)
                        source = 'family.fa'
                        if len(data)>1:
                            source = 'family.aln'
                            with (d/source).open('w') as aln:
                                run('mafft','--auto','--thread','1','family.fa',out=aln)
                        run('hmmbuild','--cpu','1','--amino','-n',f,'one.hmm',source)
                        models.write((d/'one.hmm').read_bytes())
                run('hmmsearch','--cpu','1','--noali','--tblout','hits','models.hmm','q.fa')
                for line in (d/'hits').read_text().splitlines():
                    if line and not line.startswith('#'):
                        q,_,f,_,e,b,*_ = line.split()
                        hits[q].append((-float(b),float(e),f,f,clans[f],''))
            else:
                fasta(d/'r.fa',ref)
                run('makeblastdb','-in','r.fa','-dbtype','prot','-out','db')
                run('blastp','-query','q.fa','-db','db','-max_target_seqs',str(len(ref)),
                    '-max_hsps','1','-num_threads','1','-outfmt',
                    '6 qseqid sseqid bitscore evalue nident length','-out','hits')
                for line in (d/'hits').read_text().splitlines():
                    q,s,b,e,n,l = line.split()
                    hits[q].append((-float(b),float(e),s,meta[s]['family'],meta[s]['clan'],100*int(n)/int(l)))
        except (OSError,sp.CalledProcessError) as err:
            print(err,file=log)
            return [dict(query=q,code='tool_error') for q in query]
    if not hits.keys()<=query.keys():
        raise ValueError('Unexpected query ID')
    return [rank(q,hits[q]) for q in query]


def main(method: str, name: str) -> None:
    if method not in ('M1','M2','M3'):
        raise ValueError(method)
    start = time.monotonic()
    if name=='--batch':
        name,m,q,r,seq = batch()
        query = {i:seq[i] for i in q}
        if method!='M1':
            query = add_fragments(query)
        ref = {i:seq[i] for i in r}
    else:
        m = metadata()
        q,r = fold(name,m)
        query = queries(q,m,method!='M1')
        ref = load(r,m)
    if method=='M1':
        ref = {i:s for i,s in ref.items() if SPECIES.get(m[i]['taxid'])=='Ath'}
    d = W/'mac'/name/method
    data = search(d,method,ref,query,m)
    table(W/'routes'/f'{name}.{method}.tsv' if method=='M2' else d/'calls.tsv',FIELDS,data)
    measure(d/'usage.tsv',name,method,start)
    if method=='M2':
        table(d/'threshold.tsv',FIELDS,map(threshold,data))
        measure(d/'threshold_usage.tsv',name,'M2_40',start)
    print(name,method,len(data),data[0]['code'],flush=True)


if __name__=='__main__':
    main(*sys.argv[1:])
