"""Rebuild the protein sequences, which are not part of this repository, and check them.

python3 rebuild_sequences/rebuild_sequences.py     (macOS; needs hmmsearch and pdftotext; about 1 min)
Run rebuild_sequences/fetch_sources.py first. Writes data/named_records/sequences.fa and data/external_test/*/sequences.fa.
build_ref_v2.py also writes the full data/named_records/records.tsv over the edited one (see paper/README.md).
"""
import csv
import gzip
import hashlib
import os
import subprocess
import sys
from pathlib import Path

from fetch_sources import GENOMES, PAGES, RAW, ROOT, sha

os.chdir(ROOT)  # the build scripts use relative paths, already on import
sys.path.insert(0, str(ROOT/'methods'))
import build_ref
import build_ref_v2

SUMS = ROOT/'rebuild_sequences/sequences.sha256'


def proteins(path):
    """SHA-256 of each protein, without a final stop, to its sequence."""
    found, part = {}, []

    def close():
        s = ''.join(part).upper().removesuffix('*')
        found[hashlib.sha256(s.encode()).hexdigest()] = s
        part.clear()

    with (gzip.open if path.suffix == '.gz' else open)(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                close()
            else:
                part.append(line.strip())
    close()
    return found


def main():
    if sys.platform != 'darwin':
        sys.exit('macOS only: the Word files are read with textutil')
    for d in ('work', 'data/derived'):
        Path(d).mkdir(parents=True, exist_ok=True)
    subprocess.run(['textutil', '-convert', 'txt', '-output', 'data/derived/selaginella_nelson.txt', 'data/raw/nelson_selaginella.P450s.doc'], check=True)
    build_ref.main()
    for name in PAGES:  # any version of these pages is accepted, see fetch_sources.py
        row = build_ref_v2.MANIFEST[(RAW/name).resolve()]
        if sha(RAW/name) != row['sha256']:
            print('other version of', name)
            row['sha256'] = sha(RAW/name)
    build_ref_v2.main()
    for code, name in GENOMES.items():
        found = proteins(RAW/name)
        folder = ROOT/'data/external_test'/code
        with open(folder/'records.tsv') as f:
            records = list(csv.DictReader(f, delimiter='\t'))
        with open(folder/'sequences.fa', 'w') as f:
            f.writelines(f">{r['id']}\n{found[r['sha256']]}\n" for r in records)
    bad = 0
    for line in SUMS.read_text().splitlines():
        want, path = line.split()
        ok = sha(ROOT/path) == want
        bad += not ok
        print('identical' if ok else 'DIFFERENT', path)
    return bool(bad)


if __name__ == '__main__':
    sys.exit(main())
