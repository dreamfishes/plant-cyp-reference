"""Both calibration and placement use the same tree builder."""
import os
import subprocess as sp
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from common import D, W, SEED, fasta, fold, load, measure, metadata, table, tree_ids

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import helpers

M = Path(os.environ.get('CYP_M_BIN', '/path/on/server/.conda/envs/mh4cl_review_20260816_v01/bin'))
E = Path(os.environ.get('CYP_E_BIN', '/path/on/server/.conda/envs/epa_cyp_20261218/bin'))
T = '8'


def run(d: Path, *cmd: str | Path, output: str='') -> None:
    with (d/'tools.log').open('a') as log:
        print(*cmd,file=log,flush=True)
        with (d/output if output else d/'tools.log').open('w' if output else 'a') as out:
            sp.run(cmd, cwd=d, check=True, stdout=out, stderr=log,
                   env=dict(os.environ,TMPDIR=str(d.resolve()),OMP_NUM_THREADS=T))


def build(d: Path, mode: str, seq: dict) -> tuple[float,float]:
    d.mkdir(parents=True)
    fasta(d/'ref.fa',seq)
    start = time.monotonic()
    opts = ['--auto'] if mode=='fast' else ['--localpair','--maxiterate','1000']
    run(d,M/'mafft',*opts,'--thread','1','ref.fa',output='aligned.fa')
    helpers.trim(d/'aligned.fa',d/'trim.fa',d/'cols')
    pivot = time.monotonic()
    opts = ['-fast'] if mode=='fast' else ['-B','1000']
    run(d,M/'iqtree3','-s','trim.fa','-m','LG+F+G4',*opts,'-T','1','--seed',str(SEED),'--prefix','iq')
    if not (d/'iq.treefile').stat().st_size:
        raise ValueError('Empty tree')
    return pivot-start,time.monotonic()-pivot


def calibrate(mode: str) -> dict:
    m = metadata()
    _,r = fold('Stu',m)
    ing,out = tree_ids(r,m,'71')
    n = len(ing+out)
    d = W/'timing'/mode
    start = time.monotonic()
    a,b = build(d,mode,load(ing+out,m))
    measure(d/'usage.tsv','Stu',mode,start)
    target = int((D/'max71').read_text())
    estimate = (a+b)*(target/n)**2
    result = dict(mode=mode,n=n,align_trim_s=a,tree_s=b,target=target,estimate_s=estimate,allowed=int(estimate<=10800))
    table(d/'timing.tsv','mode n align_trim_s tree_s target estimate_s allowed',[result])
    return result


if __name__=='__main__':
    with ProcessPoolExecutor(2) as pool:
        results = list(pool.map(calibrate,['fast','slow']))
    modes = [x['mode'] for x in results if x['allowed']]
    if not modes:
        sys.exit('Neither tree mode fits the protocol budget')
    (W/'timing'/'mode').write_text(modes[0]+'\n')
