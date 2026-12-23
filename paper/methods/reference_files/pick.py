"""Representatives: one sequence per family in each major plant group (the highest mean closeness to the others; ties by length, then ID)."""
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def blast(recs: dict) -> list:
    """All hits within one family of one group."""
    with tempfile.TemporaryDirectory() as t:
        d = Path(t)
        (d/'f.fa').write_text(''.join(f'>{i}\n{x["seq"]}\n' for i, x in recs.items()))
        run = lambda *a: subprocess.run(a, cwd=d, check=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True).stdout
        run('makeblastdb', '-in', 'f.fa', '-dbtype', 'prot', '-out', 'db')
        out = run('blastp', '-query', 'f.fa', '-db', 'db', '-max_target_seqs', str(len(recs)), '-max_hsps', '1',
                  '-num_threads', '1', '-outfmt', '6 qseqid sseqid nident')
    return [line.split() for line in out.splitlines()]


def closeness(recs: dict) -> dict:
    """Pairs within a group and family: identical residues in the best HSP / length of the longer sequence."""
    sets = defaultdict(dict)
    for i, x in recs.items():
        sets[x['taxon_group'], x['family']][i] = x
    pairs = {}
    with ThreadPoolExecutor(8) as p:
        jobs = sorted((v for v in sets.values() if len(v) > 2), key=len, reverse=True)
        for hits in p.map(blast, jobs):
            for q, s, n in hits:
                if q != s:
                    k = min(q, s), max(q, s)
                    pairs[k] = max(int(n)/max(len(recs[q]['seq']), len(recs[s]['seq'])), pairs.get(k, 0))
    return pairs


def representatives(ids, recs: dict, pairs: dict) -> list:
    sets = defaultdict(list)
    for i in ids:
        sets[recs[i]['taxon_group'], recs[i]['family']].append(i)
    best = []
    for v in sets.values():
        total = {i: round(sum(pairs.get((min(i, j), max(i, j)), 0) for j in v if j != i), 9) for i in v}
        best.append(min(v, key=lambda i: (-total[i], -len(recs[i]['seq']), i)))
    return sorted(best)
