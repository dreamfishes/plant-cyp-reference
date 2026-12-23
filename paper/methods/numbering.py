"""Method numbers. The protocol and everything frozen with it use the old numbers, the paper uses the new ones.

python3 methods/numbering.py      self-check
"""
import csv
import io
import re
from pathlib import Path

TABLE = '''number_in_paper\tnumber_in_protocol\tmethod
M1\tM1\tbest blastp hit, Arabidopsis reference
M2\tM2\tbest blastp hit, multi-species reference
M3\tM4\tone profile HMM per family
M4\tM6\tplacement on a reference tree
M5\tM3\tcandidate dropped during development
M6\tM5\tcandidate dropped during development
'''
NEW = {'3': '5', '4': '3', '5': '6', '6': '4'}
OLD = {b: a for a, b in NEW.items()}
# A method number stands alone or next to an underscore (m6_right, M6_mean_order_pct). CYP76M6 and checksums do not match.
TOKEN = re.compile(r'(?<![A-Za-z0-9])([Mm])([3-6])(?![A-Za-z0-9])')
RENUMBERED = True  # the result tables in this repository already carry the new numbers


def renumber(text):
    return TOKEN.sub(lambda m: m[1]+NEW[m[2]], text)


def restore(text):
    return TOKEN.sub(lambda m: m[1]+OLD[m[2]], text)


def table(path):
    """Rows of a result table of the test run, with the new method numbers."""
    text = Path(path).read_text()
    return list(csv.DictReader(io.StringIO(text if RENUMBERED else renumber(text)), delimiter='\t'))


if __name__ == '__main__':
    old = 'M1 M2_40 M3 M4 M5 M6 m6_right|M6-M2 CYP76M6 A17_HM4 m4ed89 M48 xM4'
    assert renumber(old) == 'M1 M2_40 M5 M3 M6 M4 m4_right|M4-M2 CYP76M6 A17_HM4 m4ed89 M48 xM4'
    assert restore(renumber(old)) == old == renumber(restore(old))
    assert all(renumber(b) == a for a, b, _ in (r.split('\t') for r in TABLE.splitlines()[1:]))
    print('ok')
