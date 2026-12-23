"""Self-check for build_ref.py:  python3 -I rebuild_sequences/test_build_ref.py   (after rebuild_sequences/build_ref.py)

PINNED records were checked by hand on 2026-12-18: the raw record was read in the converted Nelson file, the
residue lines were picked by eye, and length / first 10 / last 10 residues were counted from those lines alone.
"""
import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1]/d) for d in ('rebuild_sequences', 'methods')]
import build_ref as b  # noqa: E402
import helpers  # noqa: E402

PINNED = [  # id, length, first 10, last 10 ; why it is a useful check
    ('Ppa_CYP51G1', 502, 'MGDAEMQGAP', 'RYKRRQLTCD'),     # EST accession lines before the sequence, (0)/(2) marks
    ('Ppa_CYP74G1', 532, 'MDRTLVLTCT', 'TFTSLTPRSD'),     # name is 2nd token after 'CYP74x'; six BJ... lines skipped
    ('Smo_CYP797H7', 449, 'MEVAQYAVVL', 'VVSSRLPKPI'),    # '(&)' line (dropped by the first parser), internal '*'
    ('Smo_CYP51G1', 494, 'MEVKAMEADR', 'MVRYKRKLLA'),     # three variants, longest kept
    ('Atr_CYP749C1', 504, 'MVSDIFSTIL', 'QGAQIIIHSL'),
    ('Atr_CYP51G1', 488, 'MDAKDNKFLN', 'YKRCVLRAEE'),
    ('Osa_CYP733A1', 488, 'MAVFGAAVLV', 'NKYPIVAAAI'),    # unclosed phase mark '(0'
    ('Osa_CYP701A6', 506, 'MEAFVPGGAG', 'HVHLTRRGRM'),    # two 'alt exon 1' lines not used
    ('Bdi_CYP51G1', 490, 'MDLLAAEPRS', 'YKRRKLIVEN'),
    ('Bdi_CYP71C44', 519, 'MADLVHYKLL', 'LLTPKLCVYP'),
    ('Nnu_CYP97B25', 535, 'CQSTSTEEPK', 'STVCDNVKHG'),    # coordinate ranges 2027475-2027296 on sequence lines
    ('Nnu_CYP51G1a', 487, 'MDLKENKFLS', 'RYKRRRLSVE'),    # paralog letter a kept in the name
    ('Ath_CYP71B27', 503, 'MAILFCFFLV', 'LIYLVPLQRH'),    # lower-case residues 'VIDdHLK'
    ('Ath_CYP711', 522, 'MKTQHQWWEV', 'GVKLRTIKRF'),      # family-level name; two internal '*'
    ('Cpa_CYP701A21', 502, 'MSFFIFSIVL', 'PLHAIIKPRD'),   # 'GC BOUNDARY AT FAMRQA' comment not glued in
    ('Cpa_CYP51G1', 484, 'MDVDNKFFNM', 'MVRYKRRQIA'),     # papaya copy, not the Vitis CYP51G1 in the same file
    ('Ptr_CYP77A10', 514, 'MSLLSFSSAT', 'SLRAMIKPRV'),    # coordinates at both ends of each line
    ('Ptr_CYP51G1', 488, 'MTGDTDNKFL', 'RYKRRELSVN'),
    ('Stu_CYP71D220a', 509, 'MEFQFPFNFI', 'LIATPYYPSP'),  # PGSC0003DMB000000008 ID line not glued in
    ('Stu_CYP51G1', 487, 'MELGDNKILN', 'KYKRRKLSAE'),     # second, empty CYP51G1 record ignored
]
ABSENT = ['Ppa_CYP757A1', 'Ppa_CYP758G1', 'Ppa_CYP74D1', 'Cpa_CYP92A32', 'Stu_CYP9A46']  # renamed, foreign, typo

ref = helpers.read_fa('data/ref/plant_cyp_ref.fa')
for i, n, first, last in PINNED:
    s = ref[i]
    assert (len(s), s[:10], s[-10:]) == (n, first, last), (i, len(s), s[:10], s[-10:])
for i in ABSENT:
    assert i not in ref, i
assert all(len(s) >= b.MINLEN for s in ref.values())

# sequence-line rule
assert b.seq_line('1393905 MEVAQYAVVLLITLLF LVLSFQASLICLQ (&) 1393819') == 'MEVAQYAVVLLITLLFLVLSFQASLICLQ'
assert b.seq_line('1739GVGVRTCAGQNLAMV* 1918') == 'GVGVRTCAGQNLAMV*'
assert b.seq_line(' 2761 FSLYDWFLE (0) 2027475-2027296') == 'FSLYDWFLE'
assert b.seq_line('M  E  S  A  S  G  F  D  W') == 'MESASGFDW'
for comment in ['PGSC0003DMB000000008', 'BJ188328 BJ185333', 'GC BOUNDARY AT FAMRQA', 'EXON 2 IN A SEQ GAP',
                'SEQ GAP AFTER NQKAL', 'VERY SIMILAR TO FE498320', 'iTAG gene:chr01.349 100% match']:
    assert b.seq_line(comment) is None, comment
assert b.parse_name('710927435 CYP756A1 33% to 92A8', 'scan')[0] == 'CYP756A1'
assert b.parse_name('815725399 830616790 29% to CYP709C9', 'scan')[0] is None  # name after '%' is a hit, not a name
assert b.parse_name('CYP71D.59v2', 'first')[0] is None  # interim potato name
assert b.NAME.match('CYP82C8P2').group(2) == 'P2' and b.NAME.match('CYP90B20bP').group(2) == 'P'
print('test_build_ref: ok', len(PINNED), 'pinned records')
