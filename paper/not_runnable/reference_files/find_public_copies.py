"""Download public candidates once into work/reference_files. Only CRC64 checksums, taxon IDs and file names are sent.

Requests to UniProt go one at a time, because it answers 429 to parallel streams. Finished files are not fetched again.
"""
import html
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, 'methods/reference_files')
from strict import strict

from common import rows  # noqa: E402  (path set by strict)

W = Path('work/reference_files')
UP = 'https://rest.uniprot.org/uniparc/'
KP = 'https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/'
PRE = 'live/pub/10.5524/100001_101000/100627/assemblies/'
T = []
for i in range(256):
    c = i
    for _ in range(8):
        c = (c >> 1) ^ (0xD800000000000000 if c & 1 else 0)
    T.append(c)


def crc64(s: str) -> str:
    c = 0
    for b in s.encode():
        c = T[(c ^ b) & 255] ^ (c >> 8)
    return f'{c:016X}'


def get(url: str, path: Path) -> None:
    """Refusals (403, 429 after waiting, captcha) stop the run; they are not worked around."""
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    for n in range(4):
        try:
            r = urllib.request.Request(url, headers={'User-Agent': 'python-urllib'})
            with urllib.request.urlopen(r, timeout=300) as f:
                data = f.read()
            break
        except urllib.error.HTTPError as e:
            if e.code < 500 and e.code != 429 or n == 3:
                raise
            time.sleep(int(e.headers.get('Retry-After') or 0))
        except OSError:
            if n == 3:
                raise
        time.sleep(10 * (n + 1))
    tmp = path.with_name(path.name + '.part')
    tmp.write_bytes(data)
    tmp.rename(path)


def uniparc(recs: dict) -> None:
    keys = sorted({crc64(x['seq']) for x in recs.values()})
    chunks = [keys[i:i+25] for i in range(0, len(keys), 25)]
    jobs = [(UP + 'search?' + urllib.parse.urlencode(dict(
        query=' OR '.join('checksum:' + k for k in b), fields='upi,sequence', size=500)),
        W/'uniparc'/f'{n:03}.json') for n, b in enumerate(chunks)]
    for j in jobs:
        get(*j)
    want = {x['seq'] for x in recs.values()}
    seqs = {r['sequence']['value']: r['uniParcId'] for _, f in jobs for r in json.loads(f.read_text())['results']
            if r['sequence']['value'] in want}
    upi = sorted(seqs.values())
    print('UniParc exact', len(upi), 'of', len(want), flush=True)
    # Current UniProtKB entries come in batches; only sequences without one need a request of their own.
    acc = []
    for n in range(0, len(upi), 50):
        f = W/'members'/f'{n:04}.json'
        get(UP + 'search?' + urllib.parse.urlencode(dict(query=' OR '.join('upi:' + u for u in upi[n:n+50]), fields='upi,accession', size=500)), f)
        for r in json.loads(f.read_text())['results']:
            acc += [(a, r['uniParcId']) for a in r.get('uniProtKBAccessions', []) if '.' not in a]
    names = sorted({a.split('-')[0] for a, _ in acc})
    for n in range(0, len(names), 200):
        get('https://rest.uniprot.org/uniprotkb/accessions?format=tsv&size=500&fields=accession,organism_id,reviewed,sequence&accessions=' + ','.join(names[n:n+200]),
            W/'uniprotkb'/f'{n:04}.tsv')
    now = {x['Entry']: x['Sequence'] for f in (W/'uniprotkb').glob('*.tsv') for x in rows(f)}
    have = {seqs[now[a]] for a in names if now.get(a) in seqs}      # the entry may have a newer sequence
    print('with a current UniProtKB entry', len(have), flush=True)
    for u in upi:
        if u not in have:
            get(f'{UP}{u}/databases?size=500', W/'xref'/f'{u}.json')


def onekp(recs: dict) -> None:
    codes = sorted({x['accession'][:4] for x in recs.values() if re.fullmatch(r'[A-Z]{4}-\d+', x['accession'])})
    def one(c: str) -> int:
        ls = W/'onekp'/f'{c}.xml'
        get(f'{KP}?prefix={PRE}{c}-&max-keys=100', ls)
        keys = re.findall(r'<Key>([^<]*-translated-protein\.fa\.gz)</Key>', ls.read_text())
        for k in keys:
            get(KP + urllib.parse.quote(html.unescape(k)), W/'onekp'/f'{c}.fa.gz')
        if len(keys) != 1:
            print('1KP', c, 'protein files:', len(keys), flush=True)
        return len(keys)

    with ThreadPoolExecutor(8) as p:
        found = sum(p.map(one, codes))
    print('1KP samples', len(codes), 'found', found, sum(f.stat().st_size for f in (W/'onekp').glob('*.gz')), 'bytes', flush=True)


def other(recs: dict) -> None:
    for f in ('100209/Gb.pep.fa', '100613/Ginkgo_biloba.HiC.protein.fasta'):
        get(KP + 'live/pub/10.5524/100001_101000/' + f, W/'ginkgo'/Path(f).name)
    # Hansen et al. cite nucleotide records for some sequences; these are translated locally.
    acc = sorted({x['accession'] for x in recs.values() if x['source'].startswith('Hansen')
                  and re.fullmatch(r'(?:[A-Z]{4}\d{8}|[A-Z]{2}\d{6})\.\d', x['accession'])})
    get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id=' + ','.join(acc),
        W/'nuccore.fa')
    print('nucleotide accessions', len(acc), 'returned', (W/'nuccore.fa').read_text().count('>'), flush=True)


def by_taxon(recs: dict) -> None:
    taxa = sorted({x['taxid'] for x in recs.values()})
    q = lambda t: urllib.parse.urlencode(dict(query=f'taxonomy_id:{t} AND feature_id:PF00067', format='fasta'))
    for t in taxa:
        get(f'{UP}stream?{q(t)}', W/'taxon'/f'{t}.fa')


if __name__ == '__main__':
    data = strict()
    for step in sys.argv[1:]:
        {'uniparc': uniparc, 'onekp': onekp, 'taxon': by_taxon, 'other': other}[step](data)
