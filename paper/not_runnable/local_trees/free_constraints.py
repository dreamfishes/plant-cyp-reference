"""Post hoc constraints, made after the main tree was seen: the three CYP736F/G from Gnetales lie on the outgroup side and are left free.
H2s also leaves the three conifer CYP736A free. IQ-TREE accepts a constraint tree with only some of the sequences."""
import csv
import sys
from pathlib import Path

STRICT = sys.argv[1:] == ['strict']
W = Path('work/local_trees_strict/A' if STRICT else 'work/local_trees/A')
with open(W/'taxa.tsv') as f:
    t = list(csv.DictReader(f, delimiter='\t'))
FG = {r['id'] for r in t if r['subfamily'] in ('CYP736F', 'CYP736G')}
gymA = {r['id'] for r in t if r['subfamily'] == 'CYP736A' and r['group'] == '736_gym'}
assert len(FG) == 3 and len(gymA) == (0 if STRICT else 3)  # the three "conifer" CYP736A are not in the strict reference
for h, c, free in (('H2s', {'736Q', '736_gym'}, FG | gymA), ('H2bs', {'736Q', '736_gym', '736_ang'}, FG), ('H3s', {'750', '736_gym', '736_ang'}, FG)):
    a, b = [r['id'] for r in t if r['group'] in c and r['id'] not in free], [r['id'] for r in t if r['group'] not in c and r['id'] not in free]
    (W/f'{h}.constraint').write_text(f"(({','.join(a)}),{','.join(b)});\n")
    print(h, len(a), len(b), 'free', len(free))
