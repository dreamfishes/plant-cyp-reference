"""The strict reference, by the frozen rules in methods/benchmark/make_splits.py."""
import hashlib
import sys
from pathlib import Path

sys.path.insert(0, 'methods/benchmark')
from make_splits import BASE, clean, read_meta  # noqa: E402


def strict() -> dict:
    m = read_meta()
    keep = clean({i for i, x in m.items() if x['eligible'] == '1'}, m)
    if len(keep) != 4603:
        raise SystemExit(f'STOP: strict reference has {len(keep)} records, expected 4603')
    lines = (BASE/'sequences.fa').read_text().splitlines()
    seq = {h[1:]: s for h, s in zip(lines[::2], lines[1::2], strict=True)}
    for i in keep:
        if hashlib.sha256(seq[i].encode()).hexdigest() != m[i]['sha256']:
            raise ValueError(i)
        m[i]['seq'] = seq[i]
    return {i: m[i] for i in sorted(keep)}


if __name__ == '__main__':
    print(len(strict()), Path.cwd())
