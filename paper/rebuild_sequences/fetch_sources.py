"""Get the original source files into data/raw/ and check each against data/raw/MANIFEST.tsv.

python3 rebuild_sequences/fetch_sources.py              download from the recorded addresses
python3 rebuild_sequences/fetch_sources.py --from DIR   copy from a folder laid out like data/raw/ instead
Files already present with the right SHA-256 are kept. A download with another SHA-256 is saved as <name>.changed and
reported; it is never used. The exception is PAGES, web pages that differ at every visit: any version is taken, and the
check of the finished sequences decides. Exits non-zero while any file is missing. Standard library only.
"""
import csv
import hashlib
import shutil
import sys
import time
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlparse

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT/'data/raw'
# Read by build_ref.py; build_ref_v2.py also checks every file of exp04/ and external_test/citrus/.
NELSON = '''PF00067.hmm nelson_arabidopsis.dbs.html nelson_rice.dbs.html nelson_selaginella.P450s.doc nelson/moss.doc
nelson/Amborella.FASTA.htm nelson/Brachypodium.FASTA.doc nelson/Lotus.P450.set.doc nelson/papaya.doc
nelson/cottonwood566.htm nelson/potato.P450s.doc'''.split()
# Protein sets of the genome-wide species (Citrus is in external_test/citrus/).
GENOMES = {'wheat': 'exp06/pmc/7052972/Triticum_aestivum.TGACv1.pep.all.fa.gz',
           'maize': 'exp06/pmc/7052972/Zea_mays.AGPv4.pep.all.fa.gz',
           'marchantia': 'exp06/v21/MpTak1v5.1_r1.protein.fasta',
           'aesculus': 'exp06/sources/Aesch.pep',
           'conyza_bonariensis': 'exp06/sources/EbonIWGC.pep'}

# Of these only Table 2 of liao.html is read by build_ref_v2.py.
PAGES = {'exp04/ath.html', 'exp04/rice.html', 'exp04/liao.html', '../external_test/citrus/cgd.html'}


def sha(path):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def wanted():
    with open(RAW/'MANIFEST.tsv') as f:
        rows = {r['file']: r for r in csv.DictReader(f, delimiter='\t')}
    names = [n for n in rows if n in NELSON or n.startswith(('exp04/', '../external_test/citrus/'))]
    names += GENOMES.values()
    return [rows[n] for n in names]


def get(row, source=None):
    """Return ok, changed, manual or the error."""
    dest = RAW/row['file']
    if dest.is_file() and (sha(dest) == row['sha256'] or row['file'] in PAGES):
        return 'ok'
    dest.parent.mkdir(parents=True, exist_ok=True)
    new = dest.with_name(dest.name+'.changed')
    try:
        if source:
            shutil.copyfile(source/row['file'], new)
        elif not row['source_url'].startswith('https://'):
            return 'manual'
        else:
            request = urllib.request.Request(row['source_url'], headers={'User-Agent': 'fetch-sources/1.0'})
            with urllib.request.urlopen(request, timeout=60) as r, open(new, 'wb') as f:
                shutil.copyfileobj(r, f)
            time.sleep(.5)
    except OSError as e:
        return f'failed: {e}'
    if sha(new) != row['sha256'] and row['file'] not in PAGES:
        return 'changed'
    new.replace(dest)
    return 'ok'


def main():
    source = Path(sys.argv[2]).resolve() if sys.argv[1:2] == ['--from'] else None
    hosts = defaultdict(list)  # one connection per server
    for r in wanted():
        hosts[urlparse(r['source_url']).netloc].append(r)
    with ThreadPoolExecutor(len(hosts)) as pool:
        done = pool.map(lambda rows: [(r, get(r, source)) for r in rows], hosts.values())
        result = [x for part in done for x in part]
    bad = [(r, s) for r, s in result if s != 'ok']
    for r, s in bad:
        print(f"{s}\t{r['file']}\t{r['source_url'][:120]}")
    print(f'{len(result)-len(bad)} of {len(result)} source files are present')
    return bool(bad)


if __name__ == '__main__':
    sys.exit(main())
