"""Prepare a metadata-only draft. This script never creates a tag."""
import hashlib
import subprocess
from pathlib import Path

from common import rows, table

MANIFEST = Path('protocol/freeze_v3.tsv')
TAG = 'refs/tags/protocol-frozen-v3'


def inventory() -> list[dict]:
    files = {Path(p) for p in ('protocol/protocol_v3.md','protocol/protocol_v2.md','protocol/tools_v3.tsv',
                                'results/development/atlas50.tsv','methods/helpers.py','methods/evaluate.py',
                                'data/raw/PF00067.hmm')}
    for folder,patterns in [('methods/benchmark',('*.py','*.sh','*.tsv')),
                            ('data/named_records',('*.tsv',)),('data/external_test',('*.tsv','*/*.tsv')),
                            ('data/splits',('*.ids','*.tsv'))]:
        for pattern in patterns:
            files.update(Path(folder).glob(pattern))
    result = []
    for p in sorted(files):
        if p.resolve()!=Path.cwd()/p or not p.is_file():
            raise ValueError(p)
        result.append(dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    return result


def verify() -> None:
    current = inventory()
    if rows(MANIFEST)!=current:
        raise SystemExit('Freeze manifest or file digest mismatch')
    revision = subprocess.run(['git','rev-parse','--verify',TAG+'^{commit}'],capture_output=True)
    if revision.returncode:
        raise SystemExit('No matching protocol-frozen-v3 commit')
    commit = revision.stdout.decode().strip()

    def blob(path: str) -> bytes:
        result = subprocess.run(['git','cat-file','blob',f'{commit}:{path}'],capture_output=True)
        if result.returncode:
            raise SystemExit(f'Missing frozen blob: {path}')
        return result.stdout

    if blob(str(MANIFEST))!=MANIFEST.read_bytes():
        raise SystemExit('No matching protocol-frozen-v3 manifest')
    for x in current:
        if hashlib.sha256(blob(x['path'])).hexdigest()!=x['sha256']:
            raise SystemExit(f'Frozen digest mismatch: {x["path"]}')


if __name__=='__main__':
    if not subprocess.run(['git','show-ref','--verify','--quiet',TAG]).returncode:
        raise SystemExit('Already frozen')
    draft = inventory()
    table(MANIFEST,'path sha256',draft)
    print(len(draft),'draft entries')
