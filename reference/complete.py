"""Add the sequences that are not distributed here. They are taken from the original sources and checked one by one.

python3 complete.py                        download the sources, then write full/ next to this script
python3 complete.py --fasta sequences.fa   take them from the sequences.fa rebuilt for the paper instead, no download
Options: --out FOLDER (default full/), --cache FOLDER (default downloads/; files already there are not fetched again)

Python 3.9 or later, standard library only. A sequence is accepted only if its SHA-256 is the
one in not_included.tsv. Whatever cannot be found is listed in still_missing.tsv; the script then still finishes.
"""
import argparse
import csv
import hashlib
import html
import re
import struct
import time
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAGE = {'https://drnelson.uthsc.edu/arabidopsis/': 'nelson_arabidopsis.dbs.html', 'https://drnelson.uthsc.edu/rice/': 'nelson_rice.dbs.html'}
# Older pages of the same site that hold some of the sequences of those two files.
MORE = {'https://drnelson.uthsc.edu/arabidopsis/': 'https://drnelson.uthsc.edu/Arabidopsis.Blast.file.html',
        'https://drnelson.uthsc.edu/rice/': 'https://drnelson.uthsc.edu/wp-content/uploads/sites/130/resources/japonicaseqs.html'}
# Upper-case words in the comments of the Nelson files; a line with one of them is not sequence.
WORDS = set('SEQ GAP EXON EXONS BOUNDARY AT AFTER BEFORE IN TO VERY SIMILAR OF THE AND NO EST ESTS END INTRON STOP MISSING '
            'PSEUDOGENE GC NOTE FROM WITH IS ON NEW OLD SEE HERE ALT OR'.split())


def table(path):
    with open(path, encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def fetch(url, path):
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        time.sleep(2)
        r = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (compatible; python-urllib)'})
        with urllib.request.urlopen(r, timeout=120) as f:
            data = f.read()
        path.write_bytes(data)
    return path


def workbook(path):
    """Every text cell of an .xlsx file."""
    with zipfile.ZipFile(path) as z:
        for name in z.namelist():
            if name == 'xl/sharedStrings.xml' or name.startswith('xl/worksheets/sheet'):
                for cell in ET.fromstring(z.read(name)).iterfind('.//{*}si' if 'shared' in name else './/{*}is'):
                    yield ''.join(t.text or '' for t in cell.iterfind('.//{*}t'))


def word97(data):
    """Text of a Word 97 file: the OLE container, then the piece table."""
    size = 1 << struct.unpack_from('<H', data, 30)[0]
    ints = lambda b: struct.unpack(f'<{len(b)//4}I', b)
    block = lambda n: data[(n+1)*size:(n+2)*size]
    fat = [x for n in ints(data[76:512]) if n < 0xFFFFFFFA for x in ints(block(n))]

    def chain(n):
        out = []
        while n < 0xFFFFFFFA:
            out.append(block(n))
            n = fat[n]
        return b''.join(out)

    folder, streams = chain(struct.unpack_from('<I', data, 48)[0]), {}
    for i in range(0, len(folder), 128):
        e = folder[i:i+128]
        name = e[:max(struct.unpack_from('<H', e, 64)[0]-2, 0)].decode('utf-16-le')
        streams[name] = struct.unpack_from('<I', e, 116)[0]
    doc = chain(streams['WordDocument'])
    clx = chain(streams['1Table' if struct.unpack_from('<H', doc, 10)[0] & 0x200 else '0Table'])
    start, length = struct.unpack_from('<2I', doc, 418)
    clx, text = clx[start:start+length], []
    while clx[0] == 1:
        clx = clx[3+struct.unpack_from('<H', clx, 1)[0]:]
    pieces = clx[5:]
    n = (len(pieces)-4)//12
    ends = ints(pieces[:4*n+4])
    for k in range(n):
        at = struct.unpack_from('<I', pieces, 4*n+4+8*k+2)[0]
        count = ends[k+1]-ends[k]
        if at & 0x40000000:
            at = (at & 0x3FFFFFFF)//2
            text.append(doc[at:at+count].decode('cp1252', 'replace'))
        else:
            text.append(doc[at:at+2*count].decode('utf-16-le', 'replace'))
    return re.sub('[\r\x07\x0b\x0c]', '\n', ''.join(text))


def residues(line):
    """Residues of a sequence line of a Nelson file, or '' for a comment (the rules that built the data set of the paper)."""
    out = []
    for t in re.sub(r'\([\d?]{0,3}\)?', ' ', re.sub(r'\([^()]*\)', ' ', line)).split():
        if t == '&' or re.fullmatch(r'\*?\d+(-\d+)?\*?', t):
            continue
        if len(t) >= 20 and re.fullmatch(r'[A-Za-z*\-]+', t) and sum(c.islower() for c in t)*2 < len(t) or re.fullmatch(r'[A-Zx*\-]+', t):
            t = t.upper()
        m = re.fullmatch(r'(\d*)([A-Z*\-]+)(\d*)', t)
        if not m or (m[1] or m[3]) and len(m[2]) < 5:
            return ''
        out.append(m[2])
    if WORDS.intersection(out) or len(out) > 1 and re.search('[BJOUZ]', ''.join(out)):
        return ''
    return ''.join(out).replace('-', '')


def nelson(path):
    data = path.read_bytes()
    text = word97(data) if data.startswith(b'\xd0\xcf\x11\xe0') else html.unescape(re.sub('<[^>]+>', '', data.decode('latin-1')))
    body = None
    for line in text.splitlines():
        if line.startswith('>'):
            if body:
                yield ''.join(body)
            body = []
        elif body is not None:
            body.append(residues(line))
    if body:
        yield ''.join(body)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('--fasta', type=Path)
    a.add_argument('--out', type=Path, default=HERE/'full')
    a.add_argument('--cache', type=Path, default=HERE/'downloads')
    a = a.parse_args()
    have, absent = table(HERE/'reference.tsv'), table(HERE/'not_included.tsv')
    wanted = {x['sha256'] for x in absent}
    found, why = {}, {}

    def offer(s):
        s = re.sub(r'\s', '', s).upper().rstrip('*')
        for v in (s, re.sub('[^ACDEFGHIKLMNPQRSTVWY]', 'X', s.replace('*', ''))):      # as in the reference: other letters are X
            if sha(v) in wanted:
                found[sha(v)] = v

    def fasta(path):
        for r in path.read_text().split('>')[1:]:
            head, _, s = r.partition('\n')
            yield head.split()[0], re.sub(r'\s', '', s)

    public = dict(fasta(HERE/'plant_cyp_all.fa'))
    if a.fasta:
        for _, s in fasta(a.fasta):
            offer(s)
    else:
        for url in sorted({x['name_source_url'] for x in absent}):
            path = a.cache/PAGE.get(url, url.rsplit('/', 1)[-1])
            real = url
            if url in PAGE and not path.exists():
                real = MORE[url]
                why[url] = f'the address of {path.name} is not known; searched {real}'
                path = a.cache/real.rsplit('/', 1)[-1]
            try:
                for s in (workbook if path.suffix == '.xlsx' else nelson)(fetch(real, path)):
                    offer(s)
            except Exception as e:          # one source that cannot be read must not stop the others
                why[url] = f'{type(e).__name__}: {e}'
            n = [x for x in absent if x['name_source_url'] == url]
            print(f'{sum(x["sha256"] in found for x in n):4} of {len(n):3} from {url}' + (f'   ({why[url]})' if url in why else ''), flush=True)
    a.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for x in have + [x for x in absent if x['sha256'] in found]:
        s = public[x['id']] if x['id'] in public else found[x['sha256']]
        if sha(s) != x['sha256']:
            raise SystemExit(f'{x["id"]}: wrong SHA-256')
        rows.append((x['id'], x, s))
    rows.sort(key=lambda r: r[0])
    for part in ('all', 'angiosperm', 'gymnosperm', 'nonseed'):
        keep = [r for r in rows if part in ('all', r[1]['file'])]
        with open(a.out/f'plant_cyp_{part}.fa', 'w', newline='\n') as f:
            f.writelines(f'>{i} {x["name"]} {x["species"]}\n{s}\n' for i, x, s in keep)
        print(f'{a.out}/plant_cyp_{part}.fa: {len(keep)} sequences, SHA-256 checked')
    columns = [k for k in absent[0] if k in have[0]]
    with open(a.out/'reference.tsv', 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, columns, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(x for _, x, _ in rows)
    left = [x for x in absent if x['sha256'] not in found]
    with open(a.out/'still_missing.tsv', 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, list(absent[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(left)
    print(f'{len(left)} sequences still missing, listed in {a.out}/still_missing.tsv')


if __name__ == '__main__':
    main()
