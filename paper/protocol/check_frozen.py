"""Compare the frozen files and the result tables of the test run with their original SHA-256.

python3 protocol/check_frozen.py      in paper/
Tables in which only the method numbers were changed are first turned back to the numbers of the protocol. Files with other
changes cannot be compared; they are listed. Exits non-zero if any other file differs. Standard library only.
"""
import csv
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'methods'))
import numbering


def main():
    with open(ROOT/'protocol/files_here.tsv') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    count = dict.fromkeys(('unchanged', 'numbers turned back', 'other changes', 'DIFFERENT'), 0)
    for r in rows:
        data = (ROOT/r['path_here']).read_bytes()
        if r['changes'] == 'method numbers':
            data = numbering.restore(data.decode()).encode()
        same = hashlib.sha256(data).hexdigest() == r['sha256_original']
        what = {'': 'unchanged', 'method numbers': 'numbers turned back'}.get(r['changes'])
        what = 'other changes' if what is None else what if same else 'DIFFERENT'
        count[what] += 1
        if what in ('other changes', 'DIFFERENT'):
            print(what, r['path_here'], '-', r['changes'] or 'should be unchanged')
    print(', '.join(f'{v} {k}' for k, v in count.items()))
    return bool(count['DIFFERENT'])


if __name__ == '__main__':
    sys.exit(main())
