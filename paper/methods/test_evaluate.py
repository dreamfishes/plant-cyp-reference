"""Self-check for the edge-labelling rules in evaluate.py:  python3 methods/test_evaluate.py"""
import json
import tempfile
from pathlib import Path

import evaluate as ev

# outgroup O1,O2 (CYP72); CYP71 = {A1,A2} plus A3 nested next to CYP99 B1 (CYP71 paraphyletic); CYP73 = {C1}
tree = ('((Osa_CYP72A1:1{0},Osa_CYP72A2:1{1}):1{2},((Osa_CYP71A1:1{3},Osa_CYP71A2:1{4}):1{5},'
        '(Osa_CYP71A3:1{6},Osa_CYP99A1:1{7}):1{8}):1{9},Osa_CYP73A1:1{10}){11};')
outg = {'Osa_CYP72A1', 'Osa_CYP72A2'}

nodes, top = ev.parse_newick(tree)
lab, allleaves = ev.label_edges(nodes, top, outg)
by_edge = {nodes[k]['edge']: f for k, (s, f) in lab.items()}
assert len(allleaves) == 7
assert by_edge[5] == 'CYP71' and by_edge[3] == 'CYP71' and by_edge[6] == 'CYP71'
assert by_edge[8] is None and by_edge[9] is None  # mixed CYP71+CYP99
assert by_edge[2] is None  # edge to the outgroup: ingroup side is everything else
assert by_edge[0] is None and by_edge[10] == 'CYP73'
st = {nodes[k]['edge'] for k in ev.stems(lab)}
assert st == {5, 6, 7, 10}, st  # stems of pure clades; 3,4 are inside the {A1,A2} clade

jp = {'tree': tree, 'fields': ['edge_num', 'likelihood', 'like_weight_ratio', 'distal_length', 'pendant_length'],
      'placements': [{'p': [[3, 0, 0.7, 0, 0], [5, 0, 0.2, 0, 0], [8, 0, 0.1, 0, 0]], 'n': ['q1']},
                     {'p': [[9, 0, 0.6, 0, 0], [5, 0, 0.4, 0, 0]], 'n': ['q2']},
                     {'p': [[5, 0, 0.9, 0, 0], [3, 0, 0.1, 0, 0]], 'n': ['q3']}],
      'version': 3}
with tempfile.TemporaryDirectory() as t:
    p = Path(t) / 'x.jplace'
    p.write_text(json.dumps(jp))
    r = ev.epa_calls(p, outg, False)
    assert r['q1'][0] == 'CYP71' and r['q2'][0] is None and r['q3'][0] == 'CYP71'
    r = ev.epa_calls(p, outg, True)  # stem 5 unlabelled: q1 keeps 0.7 < 0.8 -> uncertain; q3 0.1 -> uncertain
    assert r['q1'][0] is None and r['q3'][0] is None
print('ok')
