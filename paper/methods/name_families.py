"""Best and second-best family of each query, by the rule of method M2.

python3 paper/methods/name_families.py hits.tsv reference/reference.tsv > families.tsv      (top folder)
hits.tsv: blastp output with the columns qseqid sseqid pident length evalue bitscore. reference.tsv: needs the columns id and family.
Ties in bit score are resolved by E-value and then by identifier. Queries without any hit are not in hits.tsv and not in the output.
Without arguments: self-check. Standard library only.
"""
import csv
import sys


def families(hits, family):
    """hits: rows of hits.tsv. Yields query, family, best hit, identity, bit score, second family, its bit score, gap."""
    queries = {}
    for query, target, identity, _, evalue, score in hits:
        queries.setdefault(query, []).append((-float(score), float(evalue), target, identity))
    for query, found in queries.items():
        found.sort()
        score, _, best, identity = found[0]
        second = next((h for h in found if family[h[2]] != family[best]), None)
        yield (query, family[best], best, identity, -score,
               *((family[second[2]], -second[0], round((score-second[0])/score, 3)) if second else ('', '', '')))


def main(hits, reference):
    with open(reference) as f:
        family = {r['id']: r['family'] for r in csv.DictReader(f, delimiter='\t')}
    with open(hits) as f:
        rows = list(csv.reader(f, delimiter='\t'))
    if missing := sorted({r[1] for r in rows}-family.keys()):
        raise SystemExit(f'{len(missing)} sequences in {hits} are not in {reference}, for example {missing[0]}. Use the reference.tsv from the folder that was searched.')
    out = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    out.writerow('query family best_hit identity bit_score second_family second_bit_score gap'.split())
    out.writerows(families(rows, family))


def check():
    rows = [r.split() for r in ('q b 50 400 1e-9 80', 'q a 60 400 1e-9 100', 'q c 55 400 1e-9 90', 'p b 50 400 0 70', 'p a 50 400 0 70', 'r a 40 400 0 50')]
    assert list(families(rows, dict(a='CYP71', b='CYP76', c='CYP71'))) == [
        ('q', 'CYP71', 'a', '60', 100, 'CYP76', 80, .2), ('p', 'CYP71', 'a', '50', 70, 'CYP76', 70, 0), ('r', 'CYP71', 'a', '40', 50, '', '', '')]
    print('ok')


if __name__ == '__main__':
    main(*sys.argv[1:]) if sys.argv[1:] else check()
