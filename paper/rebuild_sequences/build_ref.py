"""Build the reference set of Nelson-named plant P450 proteins (full length, non-pseudogene).

Usage (project root, macOS: .doc files are converted with `textutil`):
    python3 -I rebuild_sequences/build_ref.py
Reads data/raw/ (checked against data/raw/MANIFEST.tsv), writes
    data/ref/plant_cyp_ref.{fa,tsv}         main set: named, non-pseudogene, >= 400 aa, one record per name
    data/ref/parse_stats.tsv                per-species counts (headers seen / named / pseudogene / too short / kept ...)
    data/ref/parse_log.tsv                  every header that was not kept, with the reason
    data/ref/variants.tsv                   names seen more than once within a species (kept the longest)
    data/ref/clan_sources.tsv               clan of every family and where it comes from
    data/ref/seqline_diff.tsv               lines the strict sequence-line rule rejects but prep.seq_part accepts
Parsing rules (fixed before looking at results):
  * a sequence line is whitespace tokens that are all digits (coordinates) or upper-case residues ('*', '-' allowed;
    digits glued to either end allowed when >= 5 residues; a line with a word from COMMENT_WORDS, or with several
    words one of which has B/J/O/U/Z, is a comment; a >= 20-letter word that is mostly upper case is upper-cased, as is 'x')
    after removing parenthesised remarks ((0) (&) (deletion) (56-175)), '&' exon-join marks and unclosed phase marks (0 (? ;
    any other line inside a record is a comment.
    This is stricter than prep.seq_part, which deletes digits first and so accepts IDs like PGSC0003DMB000000008.
  * the name is the first header token (or, for rice/Selaginella/moss, the first full-name token before any '%' or 'to');
    interim names (CYP71D.59), subfamily-only names (CYP97B), fragment tags (-de2b, -se1[1], -un1) are not names.
  * pseudogene: name ends in P (CYP71AN18P, CYP82C8P2, CYP90B20bP) or the header says 'pseudo'; rice: prep.py rule.
  * headers naming another organism before the first '%' token are other species' sequences included by Nelson
    for comparison (Vitis in papaya, Aquilegia ESTs in lotus, tomato/tobacco in potato, conifers/algae in moss).
  * plant family numbers are 51, 71-99 and 701+ (Nelson nomenclature); other numbers are typos and are dropped.
  * moss headers that mention a rename ('change to', 'name changed') are dropped: the current name is not certain.
"""
import collections
import hashlib
import html
import re
import subprocess
import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1]/d) for d in ('rebuild_sequences', 'methods')]
import prep  # noqa: E402  (CLAN_2004, fam, collect: the first parsers)

MINLEN = prep.MINLEN
RAW = Path('data/raw')
TXT = Path('work/txt')
OUT = Path('data/ref')

# code, species, lineage, raw file, reader, name mode, foreign-organism words (header part before the first '%')
SPECIES = [
    ('Ppa', 'Physcomitrium (Physcomitrella) patens', 'bryophyte (moss)', 'nelson/moss.doc', 'doc', 'scan',
     ['lycopersicon', 'cucumis', 'picea', 'pinus', 'cycas', 'ceratopteris', 'fern', 'ceratodon', 'chlamydomonas',
      'lotus', 'medicago', 'helicosporidium', 'panax']),
    ('Smo', 'Selaginella moellendorffii', 'lycophyte', 'nelson_selaginella.P450s.doc', 'doc', 'scan', []),
    ('Atr', 'Amborella trichopoda', 'ANA-grade angiosperm', 'nelson/Amborella.FASTA.htm', 'doc', 'first', []),
    ('Osa', 'Oryza sativa', 'monocot (Poaceae)', 'nelson_rice.dbs.html', 'html', 'scan', []),
    ('Bdi', 'Brachypodium distachyon', 'monocot (Poaceae)', 'nelson/Brachypodium.FASTA.doc', 'doc', 'first', []),
    ('Nnu', 'Nelumbo nucifera', 'basal eudicot (Proteales)', 'nelson/Lotus.P450.set.doc', 'doc', 'first',
     ['aquilegia', 'japonicus']),
    ('Ath', 'Arabidopsis thaliana', 'eudicot, rosid (Brassicales)', 'nelson_arabidopsis.dbs.html', 'html', 'first', []),
    ('Cpa', 'Carica papaya', 'eudicot, rosid (Brassicales)', 'nelson/papaya.doc', 'doc', 'first', ['vitis']),
    ('Ptr', 'Populus trichocarpa', 'eudicot, rosid (Malpighiales)', 'nelson/cottonwood566.htm', 'doc', 'first', []),
    ('Stu', 'Solanum tuberosum', 'eudicot, asterid (Solanales)', 'nelson/potato.P450s.doc', 'doc', 'first',
     ['tobacco', 'nicotiana']),  # not 'tomato': potato headers say 'not in tomato', 'ortholog of ... tomato'
]

NAME = re.compile(r'^(CYP\d+[A-Z]+\d+[a-z]?)(P\d*)?([a-z]?)(v\d+)?$')  # CYP71D220a, CYP82C8P2, CYP90B20bP, CYP51G1v2
PHASE = re.compile(r'\([\d?]{0,3}\)?')
TOKEN = re.compile(r'^(\d*)([A-Z*\-]+)(\d*)$')
COMMENT_WORDS = {'SEQ', 'GAP', 'EXON', 'EXONS', 'BOUNDARY', 'AT', 'AFTER', 'BEFORE', 'IN', 'TO', 'VERY', 'SIMILAR',
                 'OF', 'THE', 'AND', 'NO', 'EST', 'ESTS', 'END', 'INTRON', 'STOP', 'MISSING', 'PSEUDOGENE', 'GC', 'NOTE',
                 'FROM', 'WITH', 'IS', 'ON', 'NEW', 'OLD', 'SEE', 'HERE', 'ALT', 'OR'}
PAREN = re.compile(r'\([^()]*\)')  # in-line remarks: (0) (&) (deletion) (56-175) (sequence gap)
SEQLIKE = re.compile(r'^\d*[A-Z*]{10,}')  # first word of a rejected line that still looks like residues
COORD = re.compile(r'^\*?\d+(-\d+)?\*?$')  # 1523816, 2027475-2027296, *11607897
SECTION = re.compile(r'^\s*(CYP\d+) [Cc]lan\b')
AA = re.compile(r'[^ACDEFGHIKLMNPQRSTVWY]')


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_manifest():
    rows = [line.rstrip('\n').split('\t') for line in open(RAW / 'MANIFEST.tsv')][1:]
    sums = {r[0]: r[3] for r in rows}
    for code, *_rest in SPECIES:
        f = dict((s[0], s[3]) for s in SPECIES)[code]
        assert f in sums, f'{f} missing from MANIFEST.tsv'
        assert sha256(RAW / f) == sums[f], f'sha256 mismatch: {f}'
    assert sha256(RAW / 'PF00067.hmm') == sums['PF00067.hmm']


def text_of(path: Path, reader: str) -> str:
    if reader == 'html':
        return html.unescape(re.sub(r'<[^>]+>', '', open(path, encoding='latin-1').read()))
    TXT.mkdir(parents=True, exist_ok=True)
    out = TXT / (path.name + '.txt')
    # several Nelson '.htm' links are Word 97 files; -format doc forces the right importer
    subprocess.run(['textutil', '-format', 'doc', '-convert', 'txt', '-output', str(out), str(path)], check=True)
    return out.read_text(encoding='utf-8')


def seq_line(line: str) -> str | None:
    """Residues ('*' kept) if the line is a sequence line, else None (strict rule, see module docstring)."""
    toks = PHASE.sub(' ', PAREN.sub(' ', line)).split()
    res = []
    for t in toks:
        if COORD.match(t) or t == '&':  # '&' = Nelson's exon-join mark
            continue
        if len(t) >= 20 and re.fullmatch(r'[A-Za-z*\-]+', t) and sum(c.islower() for c in t) * 2 < len(t):
            t = t.upper()  # Nelson marks edited residues in lower case inside sequence lines ('VIDdHLK', 'SSKlnclppg')
        if 'x' in t and re.fullmatch(r'[A-Zx*\-]+', t):
            t = t.upper()  # 'xxxxx' = unknown residues
        m = TOKEN.match(t)
        # coordinates glued to residues (rice: '1739GVGV...') only with >= 5 residues, so IDs like BJ188328 stay comments
        if not m or ((m.group(1) or m.group(3)) and len(m.group(2)) < 5):
            return None
        res.append(m.group(2))
    # upper-case comment text inside records ('GC BOUNDARY AT FAMRQA', 'EXON 2 IN A SEQ GAP', 'SEQ GAP AFTER NQKAL')
    if any(r in COMMENT_WORDS for r in res) or (len(res) > 1 and any(re.search('[BJOUZ]', r) for r in res)):
        return None
    s = ''.join(res).replace('-', '')
    return s or None


def records(text: str):
    """Yield dicts: header, raw residues ('*' kept), clan section, rejected lines that prep.seq_part would accept."""
    section, rec = None, None
    for line in text.splitlines():
        m = SECTION.match(line)
        if m:
            section = m.group(1)
        if line.startswith('>'):
            if rec:
                yield rec
            rec = {'header': line[1:].strip(), 'seq': [], 'section': section, 'diff': [], 'dropped': []}
        elif rec is not None:
            s = seq_line(line)
            if s:
                rec['seq'].append(s)
            else:
                if prep.seq_part(line):
                    rec['diff'].append(line.strip())
                toks = [t for t in PHASE.sub(' ', PAREN.sub(' ', line)).split() if not COORD.match(t)]
                if toks and SEQLIKE.match(toks[0]):
                    rec['dropped'].append(line.strip())
    if rec:
        yield rec


def parse_name(header: str, mode: str):
    """(name token, regex match) or (None, None)."""
    toks = header.split()
    if mode == 'first':
        toks = toks[:1]
    for t in toks:
        if '%' in t or t == 'to':
            break
        t = t.rstrip(',;:')
        m = NAME.match(t)
        if m:
            return t, m
    return None, None


def collect(code, path, reader, mode, foreign):
    text = text_of(RAW / path, reader)
    st = collections.Counter()
    log, kept, diffs = [], collections.defaultdict(list), []
    for r in records(text):
        h = r['header']
        raw = ''.join(r['seq'])
        st['headers'] += 1
        diffs += [(code, h, d) for d in r['diff']]
        pre = re.split(r'\S*%', h)[0].lower()
        if any(w in pre for w in foreign):
            reason = 'other_species'
        else:
            tok, m = parse_name(h, mode)
            if not m and code == 'Ath' and re.fullmatch(r'CYP\d+[A-Z]?', h.split()[0]):
                tok, m = h.split()[0], re.match(r'(CYP\d+[A-Z]?)()?()?()?', h.split()[0])  # CYP711, CYP74A, ...
            if not m:
                reason = 'no_name'
            elif code == 'Ppa' and re.search(r'chang|renam', h, re.I):
                reason = 'renamed'
            elif not (lambda f: f == 51 or 71 <= f <= 99 or f >= 701)(int(prep.fam(tok)[3:])):
                reason = 'non_plant_family'  # e.g. potato 'CYP9A46' (interim CYP96A.9): a typo we do not correct
            else:
                st['named'] += 1
                base = m.group(1) + m.group(3)  # name without variant suffix; keeps paralog letters a/b
                if code == 'Osa':
                    pseudo = tok.endswith('P') or bool(re.search(r'\$\S*P\b', h))  # prep.collect rule
                else:
                    pseudo = bool(m.group(2)) or bool(re.search(r'pseudo', h, re.I))
                seq = raw.rstrip('*')
                if pseudo:
                    reason = 'pseudogene'
                elif len(seq.replace('*', '')) < MINLEN:
                    reason = 'too_short'
                else:
                    kept[base].append({'header': h, 'raw': seq, 'section': r['section'], 'dropped': r['dropped']})
                    reason = None
        if reason:
            st[reason] += 1
            log.append((code, reason, h, len(raw.replace('*', ''))))
    variants = []
    best = {}
    for n, vs in kept.items():
        st['kept_records'] += 1 * len(vs)
        v = max(vs, key=lambda x: (len(x['raw'].replace('*', '')), -x['raw'].count('X')))  # ties: fewer X
        best[n] = v
        if len(vs) > 1:
            distinct = len({x['raw'] for x in vs})
            variants.append((code, n, len(vs), distinct, ';'.join(str(len(x['raw'].replace('*', ''))) for x in vs)))
    st['kept_names'] = len(best)
    return best, st, log, variants, diffs


def main():
    check_manifest()
    OUT.mkdir(parents=True, exist_ok=True)
    rows, stats, logs, variants, diffs = [], [], [], [], []
    sec_clan = collections.defaultdict(set)  # family -> clans from Nelson's clan section headers
    for code, sp, lin, path, reader, mode, foreign in SPECIES:
        best, st, log, var, dif = collect(code, path, reader, mode, foreign)
        stats.append((code, sp, lin, path, st))
        logs += log
        variants += var
        diffs += dif
        for n, v in sorted(best.items()):
            raw = v['raw']
            seq = AA.sub('X', raw.replace('*', ''))
            if v['section']:
                sec_clan[prep.fam(n)].add((v['section'][3:], code))
            flags = [] if re.fullmatch(r'CYP\d+[A-Z]+\d+[a-z]?', n) else ['family_level_name']
            if v['dropped']:
                flags.append('seq_line_dropped')  # a residue-like line with trailing text was not used
            if '*' in raw:
                flags.append('internal_stop')
            if 'X' in seq:
                flags.append('nonstd_residue')
            rows.append({'id': f'{code}_{n}', 'species': code, 'name': n, 'family': prep.fam(n),
                         'subfamily': (re.match(r'CYP\d+[A-Z]+', n) or [''])[0], 'length': len(seq),
                         'source': path, 'flags': flags, 'seq': seq})

    # cross-check against the first parsers (prep.collect) for rice and Selaginella: same names, same sequences
    for code, path, enc, ish in [('Osa', RAW / 'nelson_rice.dbs.html', 'latin-1', True),
                                 ('Smo', Path('data/derived/selaginella_nelson.txt'), 'utf-8', False)]:
        old = {n: re.sub('[^ACDEFGHIKLMNPQRSTVWY]', 'X', s) for n, (s, _) in prep.collect(path, enc, ish, code).items()}
        new = {r['name']: r['seq'] for r in rows if r['species'] == code}
        print(f'{code} vs prep.collect: names only-old {sorted(set(old) - set(new))} only-new '
              f'{sorted(set(new) - set(old))}; same-name different seq '
              f'{sorted(n for n in set(old) & set(new) if old[n] != new[n])}', file=sys.stderr)

    # clans: Nelson 2004 Fig. 1 first, else clan section headers of Nelson's own files, else unsourced
    clan_rows = []
    for f in sorted({r['family'] for r in rows}, key=lambda x: int(x[3:])):
        secs = sorted(sec_clan.get(f, ()))
        sec_clans = sorted({c for c, _ in secs})
        if f in prep.CLAN:
            c, src = prep.CLAN[f], 'Nelson2004_Fig1'
            note = 'conflict with section header ' + ','.join(sec_clans) if sec_clans and sec_clans != [c] else ''
        elif len(sec_clans) == 1:
            c, src, note = sec_clans[0], 'section_header:' + ','.join(sorted({s for _, s in secs})), ''
        else:
            c, src = '', 'unsourced'
            note = 'section headers disagree: ' + ','.join(sec_clans) if sec_clans else ''
        clan_rows.append((f, c, src, note))
    clan = {f: c for f, c, _, _ in clan_rows}

    with open(OUT / 'plant_cyp_ref.fa', 'w') as fa, open(OUT / 'plant_cyp_ref.tsv', 'w') as tsv:
        tsv.write('id\tspecies\tname\tfamily\tsubfamily\tclan\tlength\tsource_file\tflags\n')
        for r in rows:
            fa.write(f">{r['id']}\n{r['seq']}\n")
            tsv.write(f"{r['id']}\t{r['species']}\t{r['name']}\t{r['family']}\t{r['subfamily']}\t"
                      f"{clan[r['family']]}\t{r['length']}\tdata/raw/{r['source']}\t{','.join(r['flags'])}\n")
    keys = ['headers', 'other_species', 'no_name', 'renamed', 'non_plant_family', 'named', 'pseudogene', 'too_short', 'kept_records',
            'kept_names']
    with open(OUT / 'parse_stats.tsv', 'w') as f:
        f.write('species\tname\tlineage\tsource\t' + '\t'.join(keys) + '\n')
        for code, sp, lin, path, st in stats:
            f.write(f'{code}\t{sp}\t{lin}\tdata/raw/{path}\t' + '\t'.join(str(st[k]) for k in keys) + '\n')
            print(code, {k: st[k] for k in keys}, file=sys.stderr)
    with open(OUT / 'parse_log.tsv', 'w') as f:
        f.write('species\treason\theader\tresidues\n')
        f.writelines(f'{c}\t{r}\t{h}\t{n}\n' for c, r, h, n in logs)
    with open(OUT / 'variants.tsv', 'w') as f:
        f.write('species\tname\trecords\tdistinct_seqs\tlengths\n')
        f.writelines('\t'.join(map(str, v)) + '\n' for v in variants)
    with open(OUT / 'clan_sources.tsv', 'w') as f:
        f.write('family\tclan\tsource\tnote\n')
        f.writelines('\t'.join(r) + '\n' for r in clan_rows)
    with open(OUT / 'seqline_diff.tsv', 'w') as f:
        f.write('species\theader\trejected_line\n')
        f.writelines(f'{c}\t{h}\t{d}\n' for c, h, d in diffs)
    print('kept', len(rows), 'families', len(clan_rows), 'unsourced clan',
          [f for f, c, *_ in clan_rows if not c], file=sys.stderr)


if __name__ == '__main__':
    main()
