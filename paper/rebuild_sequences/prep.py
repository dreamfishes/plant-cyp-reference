"""Parse Nelson-named sequences (Ath, Osa, Smo), assign clans, write per-direction inputs.

Usage: python3 rebuild_sequences/prep.py <outdir>     (run from the project root)
Writes <outdir>/all.tsv, all.fa, and for each direction d in {ath_q, osa_q}:
  <outdir>/<d>/ref.fa (CYP71-clan refs + outgroups, query species excluded), <d>/query.fa (query species CYP71 clan).
"""
import collections
import html
import random
import re
import sys
from pathlib import Path

SEED = 20261218
MINLEN = 400  # "full length" cut-off, same as the 2026-12-18 trial
N_OUT_PER_CLAN = 3  # outgroup sequences per neighbouring clan per reference species

# Family -> clan, from Nelson et al. 2004 Plant Physiol 135:756, Fig. 1 (PMC514113), read off the figure header.
# Changes vs an earlier table:
#   71 clan: +719 ; 85 clan: +725 ; 86 clan: +730, +731, +732.
# Selaginella-specific families (77x-79x) are not in that figure; for them we use the clan section
# headers of Nelson's Selaginella file ("CYP71 clan sequences", "CYP72 clan sequences", ...).
CLAN_2004 = {
    '51': [51],
    '71': [71, 73, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 89, 92, 93, 98, 99, 701, 703, 705, 706, 712, 719, 723, 736],
    '72': [72, 709, 714, 715, 721, 734, 735],
    '74': [74],
    '85': [85, 87, 88, 90, 702, 707, 708, 716, 718, 720, 722, 724, 725, 728, 729, 733],
    '86': [86, 94, 96, 704, 730, 731, 732],
    '97': [97], '710': [710], '711': [711], '727': [727],
}
CLAN = {f'CYP{f}': c for c, fs in CLAN_2004.items() for f in fs}
SEQLINE = re.compile(r'^[A-Z]+$')
NAME = re.compile(r'^(CYP\d+[A-Z]+\d+[A-Z]?P?)(?:v\d+)?$')


def fam(name: str) -> str:
    return re.match(r'CYP\d+', name).group(0)


def seq_part(line: str) -> str | None:
    """Return the residues if the line is a sequence line (caps + numbering/intron marks), else None."""
    s = re.sub(r'\([\d?]{0,3}\)?|[\d\s*-]', '', line)  # numbering, '*', '-', intron-phase marks like (0) (2?) (? and unclosed (0
    return s if s and SEQLINE.match(s) else None


def read_records(text: str):
    """Yield (header, seq, section) from Nelson's text dumps; comment lines inside records are skipped."""
    section, head, seq = None, None, []
    for line in text.splitlines():
        m = re.match(r'\s*(CYP\d+) clan sequences', line)
        if m:
            section = m.group(1)
        if line.startswith('>'):
            if head is not None:
                yield head, ''.join(seq), hsec
            head, seq, hsec = line[1:].strip(), [], section
        elif head is not None:
            p = seq_part(line)
            if p:
                seq.append(p)
    if head is not None:
        yield head, ''.join(seq), hsec


def name_of(header: str) -> str | None:
    for tok in header.split()[:5]:
        m = NAME.match(tok)
        if m:
            return m.group(1)
    return None


def collect(path: Path, encoding: str, is_html: bool, sp: str):
    t = open(path, encoding=encoding).read()
    if is_html:
        t = html.unescape(re.sub(r'<[^>]+>', '', t))
    best = {}
    stats = collections.Counter()
    for h, s, sec in read_records(t):
        n = name_of(h)
        if not n:
            stats['no_name'] += 1
            continue
        # rice: $P/$PI flag; Selaginella: 'pseudogene' in the header (rice headers mention pseudogenes of other genes)
        pseudo = n.endswith('P') or bool(re.search(r'\$\S*P\b', h)) or (sp == 'Smo' and 'pseudogene' in h.lower())
        if pseudo:
            stats['pseudo'] += 1
            continue
        if len(s) < MINLEN:
            stats['short'] += 1
            continue
        if n not in best or len(s) > len(best[n][0]):  # alleles / indica+japonica copies: keep the longest
            best[n] = (s, sec)
    print(sp, dict(stats), 'kept unique names', len(best), file=sys.stderr)
    return best


def main(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for sp, path, enc, ish in [('Osa', 'data/raw/nelson_rice.dbs.html', 'latin-1', True),
                               ('Smo', 'data/derived/selaginella_nelson.txt', 'utf-8', False)]:
        for n, (s, sec) in collect(Path(path), enc, ish, sp).items():
            clan = CLAN.get(fam(n)) or (sec[3:] if sec else None)
            if sp == 'Smo' and sec and CLAN.get(fam(n)) and CLAN[fam(n)] != sec[3:]:
                print('clan conflict', n, CLAN[fam(n)], sec, file=sys.stderr)
            rows.append((sp, n, clan, s))
    name = None
    ath = {}
    for line in open('data/derived/ath_full.fa'):
        if line.startswith('>'):
            name = line[1:].split()[0]
            ath[name] = ''
        else:
            ath[name] += line.strip().replace('*', '')
    for n, s in ath.items():
        rows.append(('Ath', n, CLAN.get(fam(n)), s))  # ath_full.fa already = non-pseudo named genes
    unk = sorted({fam(n) for _, n, c, _ in rows if c is None})
    print('families with no clan (dropped):', unk, file=sys.stderr)
    rows = [r for r in rows if r[2] is not None]
    rows = [(sp, n, c, re.sub('[^ACDEFGHIKLMNPQRSTVWY]', 'X', s)) for sp, n, c, s in rows]  # 2 stray 'O' -> X for MAFFT
    with open(out / 'all.tsv', 'w') as f:
        f.write('id\tspecies\tname\tfamily\tclan\tlength\n')
        for sp, n, c, s in rows:
            f.write(f'{sp}_{n}\t{sp}\t{n}\t{fam(n)}\t{c}\t{len(s)}\n')
    with open(out / 'all.fa', 'w') as f:
        for sp, n, c, s in rows:
            f.write(f'>{sp}_{n}\n{s}\n')
    rng = random.Random(SEED)
    for d, q, refs in [('ath_q', 'Ath', ('Osa', 'Smo')), ('osa_q', 'Osa', ('Ath', 'Smo'))]:
        (out / d).mkdir(exist_ok=True)
        ref = [r for r in rows if r[0] in refs and r[2] == '71']
        for sp in refs:  # outgroups: neighbouring multi-family clans 72 and 85, one sequence per family, sampled
            for c in ('72', '85'):
                byfam = collections.defaultdict(list)
                for r in rows:
                    if r[0] == sp and r[2] == c:
                        byfam[fam(r[1])].append(r)
                fams = sorted(byfam)
                rng.shuffle(fams)
                ref += [rng.choice(sorted(byfam[fm])) for fm in fams[:N_OUT_PER_CLAN]]
        qry = [r for r in rows if r[0] == q and r[2] == '71']
        assert not {r[0] for r in ref} & {q}
        for fn, rs in (('ref.fa', ref), ('query.fa', qry)):
            with open(out / d / fn, 'w') as f:
                for sp, n, c, s in rs:
                    f.write(f'>{sp}_{n}\n{s}\n')
        print(d, 'ref', len(ref), 'outgroup', sum(r[2] != '71' for r in ref), 'query', len(qry), file=sys.stderr)


if __name__ == '__main__':
    main(Path(sys.argv[1]))
