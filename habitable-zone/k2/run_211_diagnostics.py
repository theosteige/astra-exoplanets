"""Verify the K2 photometry supplement and optionally recalculate from cached K2 files.

No calls to archive services are permitted inside the replay. Original outputs
are compared to new files in an isolated directory and are never overwritten.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.request

ROOT = Path(__file__).resolve().parent
SUB = Path('findings/secondary/211904757')
BASE = SUB / 'reduction'
OLD = SUB / 'old_dip'
MANIFEST = SUB / 'diagnostics_sha256.json'
CONTROL = '964e781a5a91eb67be6a32dfef2e63be6ce99e50e76f22bdd1d7478acf735f65'
MODULES = (
    'replay_control_211904757', 'reduction_mix_211904757', 'export_211904757',
    'single211_history', 'single211_background', 'single211_pixels',
    'single211_aliases', 'old211_joint', 'old211_intervals', 'old211_pixels',
    'old211_export', 'old211_posterior', 'old211_alignment', 'check_export_211904757',
)
FROZEN = {'CONTROL_LOCK.json', 'DESIGN.md', 'CHOICE.md', 'noise_model.csv',
          'window_performance.csv', 'window_controls.csv.gz', 'archive_inventory.json'}
# Missing cached data must never trigger an implicit retrieval.
RUNNER = """
import runpy, sys
def offline(event, args):
    if event in ('socket.connect', 'socket.getaddrinfo'):
        raise RuntimeError('K2 replay requires a populated local cache')
sys.addaudithook(offline)
runpy.run_module(sys.argv[1], run_name='__main__')
"""


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify():
    assert digest(ROOT/BASE/'CONTROL_LOCK.json') == CONTROL
    table = json.loads((ROOT/MANIFEST).read_text())
    lock = json.loads((ROOT/BASE/'CONTROL_LOCK.json').read_text())
    for file, code in [*table.items(), *lock['inputs'].items()]:
        if digest(ROOT/file) != code:
            raise ValueError('Registered file mismatch: ' + file)
    print('Verified', len(table), 'supplement files including the original weight lock.', flush=True)
    return [Path(f) for f in table if
            ((BASE in Path(f).parents and Path(f).name not in FROZEN)
             or OLD in Path(f).parents) and not f.endswith('.md')]


def k2phot():
    """Explicit opt-in download of two published K2 CSVs only, validated before saving."""
    where = ROOT/'archive/records/211904757'
    where.mkdir(parents=True, exist_ok=True)
    with (ROOT/SUB/'exofop/attachments.csv').open() as stream:
        records = [r for r in csv.DictReader(stream) if r['fid'] in {'440864', '753656'}]
    assert len(records) == 2
    for r in records:
        f = where / r['name']
        if not f.is_file():
            assert r['url'] == 'https://exofop.ipac.caltech.edu/tess/get_file.php?id='+r['fid']
            with urllib.request.urlopen(r['url'], timeout=90) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != r['sha256']:
                raise ValueError('K2phot archive snapshot changed for ' + r['name'])
            with f.open('xb') as fd:
                fd.write(data)
        assert digest(f) == r['sha256']
        print('Verified', r['name'], flush=True)


def stage(temp):
    # Create real output folders and link unchanged ancestors and immutable inputs.
    for rel in [Path('.'), Path('findings'), Path('findings/secondary'), SUB]:
        for p in (ROOT/rel).iterdir():
            dst = temp/rel/p.name
            if p.name in {'__pycache__', 'tmp'} or p.name.startswith('.'):
                continue
            if p.relative_to(ROOT) in [*BASE.parents, BASE, OLD]:
                dst.mkdir(exist_ok=True)
            else:
                dst.symlink_to(p, target_is_directory=p.is_dir())
    (temp/'tmp').mkdir()
    for name in FROZEN:
        (temp/BASE/name).symlink_to(ROOT/BASE/name)


def compare(outputs, temp):
    import pandas as pd
    exact = 0
    for rel in outputs:
        before, after = ROOT/rel, temp/rel
        if not after.is_file() or after.is_symlink():
            raise ValueError('No independently created output: ' + str(rel))
        if digest(before) == digest(after):
            exact += 1
            continue
        if before.name.endswith(('.csv', '.csv.gz')):
            # Floating-point and compression tolerances only. Row order,
            # categorical values, data types and table sizes must match.
            pd.testing.assert_frame_equal(pd.read_csv(before), pd.read_csv(after),
                                          check_exact=False, atol=1.e-5, rtol=1.e-7)
        else:
            raise ValueError('Non-tabular output changed: ' + str(rel))
        print('Within numerical tolerance:', rel, flush=True)
    print('Calculated', len(outputs), 'new tables and profiles,', exact, 'byte identical.', flush=True)


def run():
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reproduce', action='store_true', help='Run all diagnostics from local K2 cache')
    parser.add_argument('--fetch-k2phot', action='store_true', help='Populate two K2phot CSVs from ExoFOP')
    args = parser.parse_args()
    for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS'):
        os.environ[key] = '1'
    os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
    outputs = verify()
    if args.fetch_k2phot:
        k2phot()
    def engine(module, path):
        print('Replaying', module, flush=True)
        subprocess.run([sys.executable, '-u', '-c', RUNNER, module], cwd=path, check=True)
    if args.reproduce:
        with tempfile.TemporaryDirectory(prefix='k2-211-') as directory:
            temp = Path(directory)
            stage(temp)
            for module in MODULES:
                engine(module, temp)
            compare(outputs, temp)
        verify()
    else:
        engine('check_export_211904757', ROOT)


if __name__ == '__main__':
    run()
