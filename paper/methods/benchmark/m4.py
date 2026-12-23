"""Reference placement. Never pass query proteins to reference alignment or tree inference."""
import json
import os
import subprocess as sp
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from common import batch as read_batch, FIELDS, SEED, SPECIES, W, fasta, fold, load, measure, metadata, rows, table, tree_ids
from fragments import add_fragments, queries
from tree import E, M, T, build, helpers, run
import evaluate

TOOL_ERRORS = (sp.CalledProcessError,OSError,ValueError,KeyError,AssertionError)


def fallback(x: dict) -> dict:
    return dict(x,mode='fallback',code='outside_tree' if x['code']=='ok' else x['code'])


def placements(j: dict, ref: dict, out: set, clan: str) -> dict:
    nodes,root = evaluate.parse_newick(j['tree'])
    leaves = [n for n in nodes if not n['children']]
    if len(leaves)!=len(ref) or {n['name'] for n in leaves}!=ref.keys():
        raise ValueError('Unexpected reference tree leaves')
    # evaluate.py takes the family from the name. Supply unique labels even for opaque IDs.
    labels = {i:f'{ref[i]}_{k}' for k,i in enumerate(ref)}
    for leaf in leaves:
        leaf['name'] = labels[leaf['name']]
    lab,_ = evaluate.label_edges(nodes,root,{labels[i] for i in out})
    edges = {nodes[k]['edge']:f for k,(_,f) in lab.items()}
    ei,li = (j['fields'].index(k) for k in ('edge_num','like_weight_ratio'))
    result = {}
    for pq in j['placements']:
        weights = Counter()
        for p in pq['p']:
            weights[edges[p[ei]]] += p[li]
        ranked = sorted((f for f in weights if f),key=lambda f:(-weights[f],f))
        best = ranked[0] if ranked else ''
        second = ranked[1] if len(ranked)>1 else ''
        ok = weights[best]>=evaluate.LWR_MIN
        for n in pq.get('n',pq.get('nm',[])):
            q = n if isinstance(n,str) else n[0]
            if q in result:
                raise ValueError('Duplicate placement')
            result[q] = dict(query=q,family=best if ok else '',clan=clan,mode='tree',
                             code='ok' if ok else 'low_lwr',best=best,score=weights[best],
                             second=second,second_score=weights[second] if second else '',
                             unlabelled=weights[None],tie=int(bool(second) and weights[best]==weights[second]))
    return result


def complete(batch: dict, calls: dict, clan: str) -> dict:
    if not calls.keys()<=batch.keys():
        raise ValueError('Unexpected placement query')
    return {q:calls.get(q,dict(query=q,code='no_placement',mode='tree',clan=clan)) for q in batch}


def place(d: Path, mode: str, clan: str, ing: list, out: list, m: dict, qs: dict, sequences: dict | None=None) -> dict:
    ref = ing+out
    build(d,mode,load(ref,m) if sequences is None else {i:sequences[i] for i in ref})
    run(d,E/'raxml-ng','--evaluate','--msa','trim.fa','--tree','iq.treefile','--model','LG+FC+G4',
        '--seed',str(SEED),'--threads',T,'--prefix','eval','--force','perf_threads')
    result = {}
    for tag,flag in [('full','--add'),('frag','--addfragments')]:
        batch = {q:s for q,s in qs.items() if ('__' in q)==(tag=='frag')}
        if not batch:
            continue
        try:
            p = d/tag
            p.mkdir()
            fasta(p/'q.fa',batch)
            run(p,M/'mafft',flag,'q.fa','--keeplength','--thread','1','../aligned.fa',output='combined.fa')
            helpers.apply(d/'aligned.fa',p/'combined.fa',d/'cols',p/'aligned.fa')
            if set(helpers.read_fa(p/'aligned.fa'))!=batch.keys():
                raise ValueError('Query alignment mismatch')
            run(p,E/'epa-ng','--tree','../eval.raxml.bestTree','--model','../eval.raxml.bestModel',
                '--ref-msa','../trim.fa','--query','aligned.fa','-T',T,'-w','.',
                '--filter-acc-lwr','0.999','--filter-max','100')
            calls = placements(json.loads((p/'epa_result.jplace').read_text()),{i:m[i]['family'] for i in ref},
                               set(out),clan)
            result.update(complete(batch,calls,clan))
        except TOOL_ERRORS as err:
            print(d,tag,repr(err),flush=True)
            result.update({i:dict(query=i,clan=clan,mode='tree',code='tool_error') for i in batch})
    return result


def main(name: str) -> None:
    start = time.monotonic()
    sequences = None
    if name=='--batch':
        name,m,q,r,sequences = read_batch()
        seq = add_fragments({i:sequences[i] for i in q})
    else:
        m = metadata()
        q,r = fold(name,m)
        seq = queries(q,m)
    routes = rows(W/'routes'/f'{name}.M2.tsv')
    if [x['query'] for x in routes]!=list(seq):
        raise ValueError('M2 route IDs differ')
    mode = (W/'routes/mode').read_text().strip()
    if mode not in ('fast','slow'):
        raise ValueError(mode)
    base = W/'m4'/name
    result = {x['query']:fallback(x) for x in routes}
    for clan in sorted({x['clan'] for x in routes if x['code']=='ok'}):
        ing,out = tree_ids(r,m,clan)
        if not ing:
            continue
        batch = {x['query']:seq[x['query']] for x in routes if x['code']=='ok' and x['clan']==clan}
        try:
            result.update(place(base/clan,mode,clan,ing,out,m,batch,sequences))
        except TOOL_ERRORS as err:
            print(name,clan,repr(err),flush=True)
            result.update({i:dict(query=i,clan=clan,mode='tree',code='tool_error') for i in batch})
    table(base/'calls.tsv',FIELDS,result.values())
    measure(base/'usage.tsv',name,'M4',start)
    print(name,Counter(x['code'] for x in result.values()),flush=True)


if __name__=='__main__':
    if os.environ.get('CYP_SINGLE')=='1':
        main('--batch')
    else:
        with Pool(int(os.environ.get('CYP_FOLD_WORKERS', '3')),maxtasksperchild=1) as pool:
            pool.map(main,list(SPECIES.values()),chunksize=1)
