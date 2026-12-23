"""Metadata only. Each coverage draw is an exact delta against its order reference."""
import random
import re
from collections import defaultdict
from pathlib import Path

from common import S, SEED, SPECIES, rows, table, tree_ids

BASE = Path('data/named_records')
EXT = Path('data/external_test')
GOLD = Path('methods/benchmark/gold.tsv')
# A complete member name, including chromosome suffixes.
FULL = re.compile(r'CYP\d+[A-Z]+\d+[ab]?(?:[vV]\d+[ab]?)?(?:_\w+)?')
EXCLUDE = set('ortholog_label ambiguous_1kp_taxon secondary_compilation later_name_note source_partial'.split())


def index(file: str, key: str) -> dict:
    data = rows(BASE/file)
    d = {x[key]:x for x in data}
    if len(d)!=len(data):
        raise ValueError(file)
    return d


def read_meta() -> dict:
    t = index('taxonomy.tsv','species')
    s = index('species_sets.tsv','species')
    e = index('eligibility.tsv','id')
    m = index('records.tsv','id')
    if e.keys()!=m.keys() or t.keys()!=s.keys():
        raise ValueError('Inconsistent table keys')
    fixes = {x['original']:x for x in rows(BASE/'species_label_fixes.tsv')}
    for i,x in m.items():
        sp = x['species']
        if x['taxon_group']!=s[sp]['taxon_group'] or x['name']!=e[i]['name']:
            raise ValueError(i)
        x.update(taxid=t[sp]['taxid'], order=t[sp]['order'], eligible=e[i]['eligible'],
                 ambiguous=e[i]['ambiguous_1kp_taxon'])
        if sp=='Azolla fuliculoides':
            x.update(taxid=fixes[sp]['taxid'],order='Salviniales')
            if e[i]['failures']=='unresolved_taxon':
                x['eligible'] = '1'
        if x['source'].startswith('Nelson_') and SPECIES[x['taxid']] != x['source'][7:]:
            raise ValueError(i)
    return m


def save(name: str, pool: set) -> None:
    (S/(name+'.ids')).write_text(''.join(i+'\n' for i in sorted(pool)))


def clean(pool: set, m: dict) -> set:
    chosen = {}
    for i in sorted(pool, key=lambda i:(-int(m[i]['length']),i)):
        x = m[i]
        if x['ambiguous'] != '1' and not EXCLUDE.intersection(x['flags'].split(',')):
            chosen.setdefault((x['taxid'], x['name']), i)
    return set(chosen.values())


def gold_records(m: dict) -> dict:
    tiers = {x['code']:x for x in rows(EXT/'tiers.tsv') if x['code']}
    result = {}
    for g in rows(GOLD):
        code,sp = g['code'],g['species']
        t = tiers[code]
        if not re.fullmatch('[a-z_]+',code) or sp!=t['species'] or g['tier'] not in ('A','B','C','unverified'):
            raise ValueError(g)
        taxa = {x['taxid'] for x in m.values() if x['species']==sp}
        if len(taxa)>1 or '' in taxa:
            raise ValueError(sp)
        # A species absent from the reference needs no invented NCBI TaxID.
        taxid = next(iter(taxa),sp)
        chosen = {}
        for x in sorted(rows(EXT/code/'records.tsv'),key=lambda x:(-int(x['length']),x['id'])):
            if x['species']!=sp or not x['gene_id'] or not re.fullmatch('[0-9a-f]{64}',x['sha256']):
                raise ValueError(x['id'])
            if int(x['length'])>=400 and FULL.fullmatch(x['name']):
                x.update(order=t['order'],taxid=taxid,gold=code,grade=g['tier'])
                chosen.setdefault(x['gene_id'],x)
        if len(chosen)!=int(t['qualifying_genes']):
            raise ValueError(code)
        for x in chosen.values():
            i = x['id']
            if i in m or i in result or '__' in i or not re.fullmatch('[a-zA-Z0-9_.-]+',i):
                raise ValueError(i)
            result[i] = x
    return result


def exclude(q: set, pool: set, m: dict) -> set:
    hashes = {m[i]['sha256'] for i in q}
    taxa = {m[i]['taxid'] for i in q if 'gold' in m[i]}
    return {i for i in pool if m[i]['sha256'] not in hashes and m[i]['taxid'] not in taxa}


def main() -> None:
    m = read_meta()
    eligible = {i for i,x in m.items() if x['eligible']=='1'}
    dev = {i for i in eligible if m[i]['taxid'] in SPECIES}
    external = gold_records(m)
    gold = set(external)
    gold_ids = {x['taxid'] for x in external.values()}
    strict = clean(eligible,m)
    tx = {i for i in strict-dev if m[i]['taxid'] not in gold_ids}
    m.update(external)
    S.mkdir(exist_ok=True)
    for name,pool in [('development',dev),('compilation',tx),('gold',gold)]:
        save(name,pool)
    summary, draws = [], []
    rng = random.Random(SEED)

    def split(name: str, q: set, pool: set, control: bool=False) -> None:
        ref = exclude(q,pool,m)
        by = defaultdict(set)
        for i in ref:
            by[m[i]['family']].add(m[i]['taxid'])
        known = {i for i in q if by[m[i]['family']]}
        k2 = {i for i in known if len(by[m[i]['family']])>=2}
        save(name+'.query',q)
        save(name+'.ref',ref)
        summary.append(dict(fold=name,n=len(q),ref=len(ref),K=len(known),U=len(q-known),
                            K2=len(k2),tree71=sum(map(len,tree_ids(sorted(ref),m,'71')))))
        if control:
            save(name+'.K2', k2)
            for f in sorted({m[i]['family'] for i in k2}):
                queries = sorted(i for i in k2 if m[i]['family']==f)
                for rep in range(1,21):
                    keep = rng.choice(sorted(by[f], key=int))
                    drop = sorted(i for i in ref if m[i]['family']==f and m[i]['taxid']!=keep)
                    draws.append(dict(fold=name,family=f,draw=rep,keep_taxid=keep,
                                      query_ids=','.join(queries),remove_ids=','.join(drop),
                                      n=len(queries),ref=len(ref)-len(drop),K=len(queries),U=0,K2=0))

    for taxid,code in SPECIES.items():
        q = {i for i in dev if m[i]['taxid']==taxid}
        split(code,q,dev-q)
    for field,prefix,pool in [('order','order',tx),('taxon_group','group',tx),('gold','gold',gold)]:
        for value in sorted({m[i][field] for i in pool}):
            q = {i for i in pool if m[i][field]==value}
            if field=='order' and len(q)<30:
                continue
            if not value or not re.fullmatch('[A-Za-z0-9_]+',value):
                raise ValueError(value)
            for suffix,source in [('',strict),('.all',eligible)]:
                key = 'taxid' if field=='gold' else field
                held = {m[i][key] for i in q}
                ref = {i for i in source if m[i][key] not in held}
                split(f'{prefix}_{value}{suffix}',q,ref,field=='order' and not suffix)
                if field=='gold':
                    orders = {m[i]['order'] for i in q}
                    other = {i for i in ref if m[i]['order'] not in orders}
                    if other!=ref:
                        split(f'gold_{value}_order{suffix}',q,other)
    table(S/'counts.tsv','fold n ref K U K2 tree71',summary)
    table(S/'coverage.tsv','fold family draw keep_taxid query_ids remove_ids n ref K U K2',draws)


if __name__=='__main__':
    main()
