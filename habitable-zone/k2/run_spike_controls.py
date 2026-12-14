"""Check or replay the supplementary isolated-pixel experiment offline."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from run_211_diagnostics import ROOT, OLD, RUNNER, stage, verify, compare, digest

REPORT = OLD/'three'
INDEX = REPORT/'spike_sha256.json'


def check():
    verify()
    data=json.loads((ROOT/INDEX).read_text())
    for p,h in data.items():
        assert digest(ROOT/p)==h, p
    print('Verified',len(data),'pixel experiment files.',flush=True)
    return [Path(key) for key in data if key.endswith('.csv')]


def main():
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--reproduce', action='store_true',help='Recompute from the same local K2 products')
    args=cli.parse_args()
    outputs=check()
    if not args.reproduce:
        return
    for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS',
                'VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[key]='1'
    os.environ['PYTHONDONTWRITEBYTECODE']='1'
    with TemporaryDirectory(prefix='k2-spike-') as directory:
        temp=Path(directory)
        stage(temp)
        (temp/REPORT).mkdir()
        for name in (OLD/'three_profiles.csv',REPORT/'injections.csv'):
            (temp/name).symlink_to(ROOT/name)
        for module in ('old211_singular_pixel','old211_spike_controls'):
            subprocess.run([sys.executable,'-u','-c',RUNNER,module],cwd=temp,check=True)
        compare(outputs,temp)
    check()


if __name__=='__main__':
    main()
