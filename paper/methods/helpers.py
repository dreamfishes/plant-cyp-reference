"""Small steps shared by the scripts: trimming, fragments, model names.

  helpers.py trim   <ref_aln.fa> <out.fa> <cols.txt>          drop columns with >= 90 % gaps among reference rows
  helpers.py apply  <ref_aln.fa> <ref+query_aln.fa> <cols.txt> <out.fa>
                    take query rows from a `mafft --keeplength` output, check reference rows are unchanged, keep cols
  helpers.py frags  <query.fa> <domtblout> <out.fa>            3 fragments of ~110 aa per query (start/mid/end of domain)
  helpers.py model  <iqtree .iqtree file>                      print the best model in RAxML-NG syntax
"""
import re
import sys

GAP_MAX = 0.9
FRAG = 110


def read_fa(p):
    d, n = {}, None
    for line in open(p):
        if line.startswith('>'):
            n = line[1:].split()[0]
            d[n] = []
        else:
            d[n].append(line.strip())
    return {k: ''.join(v) for k, v in d.items()}


def write_fa(d, p):
    with open(p, 'w') as f:
        for k, v in d.items():
            f.write(f'>{k}\n{v}\n')


def trim(aln, out, colsf):
    a = read_fa(aln)
    L = len(next(iter(a.values())))
    cols = [i for i in range(L) if sum(s[i] == '-' for s in a.values()) / len(a) < GAP_MAX]
    write_fa({k: ''.join(s[i] for i in cols) for k, s in a.items()}, out)
    open(colsf, 'w').write(' '.join(map(str, cols)) + '\n')
    print(f'trim: {L} -> {len(cols)} columns', file=sys.stderr)


def apply(refaln, combined, colsf, out):
    ref, comb = read_fa(refaln), read_fa(combined)
    cols = list(map(int, open(colsf).read().split()))
    for k, s in ref.items():
        assert comb[k].upper() == s.upper(), f'reference row changed: {k}'
    q = {k: s.upper() for k, s in comb.items() if k not in ref}
    assert all(len(s) == len(next(iter(ref.values()))) for s in q.values())
    write_fa({k: ''.join(s[i] for i in cols) for k, s in q.items()}, out)
    print(f'apply: {len(q)} query rows', file=sys.stderr)


def frags(query, domtbl, out):
    seqs = read_fa(query)
    dom = {}
    for line in open(domtbl):
        if line.startswith('#'):
            continue
        f = line.split()
        name, ievalue, env_from, env_to = f[0], float(f[12]), int(f[19]), int(f[20])
        if name not in dom or ievalue < dom[name][0]:
            dom[name] = (ievalue, env_from, env_to)
    res = {}
    for n, s in seqs.items():
        _, a, b = dom.get(n, (None, 1, len(s)))  # no domain hit: use the whole sequence
        mid = (a + b) // 2
        for tag, start in (('start', a), ('mid', mid - FRAG // 2), ('end', b - FRAG + 1)):
            start = max(1, min(start, len(s) - FRAG + 1))
            res[f'{n}__{tag}'] = s[start - 1:start - 1 + FRAG]
    write_fa(res, out)
    print(f'frags: {len(seqs)} queries, {len(seqs) - len([n for n in seqs if n in dom])} without PF00067 hit',
          file=sys.stderr)


def model(iqtree):
    t = open(iqtree).read()
    m = re.search(r'Best-fit model according to BIC: (\S+)', t).group(1)
    parts = m.split('+')
    out = [parts[0]]
    for p in parts[1:]:
        if p == 'F':
            out.append('FC')  # IQ-TREE +F = empirical frequencies
        elif re.fullmatch(r'G\d+', p):
            out.append(p)
        else:
            sys.exit(f'model component not handled: {p} in {m}')
    print('+'.join(out))


if __name__ == '__main__':
    {'trim': trim, 'apply': apply, 'frags': frags, 'model': model}[sys.argv[1]](*sys.argv[2:])
