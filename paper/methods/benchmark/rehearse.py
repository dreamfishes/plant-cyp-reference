"""Create a private mock external species entirely from the pinned development set."""
from contextlib import chdir
from pathlib import Path
from tempfile import mkdtemp

from common import S, fasta, fold, load, metadata, table
from make_splits import BASE, EXT, GOLD, clean, exclude, gold_records, read_meta, save
from run_once import execute, preflight, reserve


def main() -> None:
    dev = metadata()
    query,ref = fold('Ppa',dev)
    seq = load(query+ref,dev)
    source = read_meta()
    m = {i:source[i] for i in seq}
    external = [dict(m[i],id='mock_'+i,gene_id=i) for i in query]
    root = Path(mkdtemp(prefix='mock_',dir='work')).resolve()
    print(root,flush=True)
    with chdir(root):
        for folder,records,proteins in [(BASE,list(m.values()),seq),
                (EXT/'mock',external,{'mock_'+i:seq[i] for i in query})]:
            table(folder/'records.tsv',' '.join(records[0]),records)
            fasta(folder/'sequences.fa',proteins)
        sp = m[query[0]]['species']
        table(GOLD,'code tier species',[dict(code='mock',tier='A',species=sp)])
        table(EXT/'tiers.tsv','code species order qualifying_genes',
              [dict(code='mock',species=sp,order=m[query[0]]['order'],qualifying_genes=len(query))])
        gold = gold_records(m)
        pool = clean(set(m),m)
        m.update(gold)
        q = set(gold)
        r = exclude(q,pool,m)
        assert len(q)==len(query) and r==clean(set(ref),m)
        S.mkdir()
        save('gold_mock.query',q)
        save('gold_mock.ref',r)
        preflight()
        execute(reserve('gold_mock'),'gold_mock',m,sorted(q),sorted(r))


if __name__=='__main__':
    main()
