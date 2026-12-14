"""EPIC 211904757. Refit discovery, replay the held-out test, and rerun follow-up.

Run with a clean Python 3.12 virtual environment from the habitable-zone
directory. See reports/epic211904757/sources/README.md for setup and scope.
The original holdout is already spent. Reproduction does not add evidence.
"""
from pathlib import Path
import argparse, gzip, hashlib, json, os, shutil, subprocess, sys, tempfile

BASE = Path(__file__).resolve().parents[1]
DATA = BASE/'reports/epic211904757/sources'
SAVED = '99bbd9a79c80a190a9704fe0bf5d2a45012b1662676544fc8b7b06b300171605'
TARGET = Path('k2/findings/secondary/211904757')
def digest(f):
    with f.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def verify_source():
    manifest = DATA/'manifest.json'
    assert digest(manifest) == SAVED
    m = json.loads(manifest.read_bytes())
    assert len(m['rebuilt']) == 4 and len(m['archive']) == 36
    for name, expected in m['archive'].items():
        assert digest(DATA/name) == expected, name
    spec = json.loads((DATA/'k2targets.csv.json').read_bytes())
    full = gzip.decompress((DATA/'k2targets.csv.gz').read_bytes())
    assert len(full) == spec['size']
    assert hashlib.sha256(full).hexdigest() == spec['sha256'] == m['roster']
    return m, full

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', type=Path, help='write a new JSON receipt outside the archive')
    parser.add_argument('--audit', action='store_true', help='verify sealed inputs and tabulated recovery only')
    parser.add_argument('--fresh-followup', action='store_true', help='try exact external responses from the live archives')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Enable Python assertions for all integrity tests')
    if args.record and args.record.exists():
        raise FileExistsError(args.record)
    manifest, roster = verify_source()
    answer = {'sources': SAVED, 'roster': manifest['roster'], 'audit_only': args.audit}
    with tempfile.TemporaryDirectory(prefix='epic211_') as work:
        root = Path(work)
        env = os.environ.copy()
        for key in ('OMP','OPENBLAS','NUMEXPR','MKL','BLIS'):
            env[key + '_NUM_THREADS'] = '1'
        env.update(VECLIB_MAXIMUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1', MPLCONFIGDIR=str(root/'mpl'))
        # No local edits to the signed inputs. All new analyses go to temporary storage.
        shutil.copytree(BASE/'k2',root/'k2',ignore=shutil.ignore_patterns('__pycache__','archive','tmp'))
        f = root/'k2/archive/nasa_k2.csv'
        f.parent.mkdir(exist_ok=True)
        f.write_bytes(roster)
        cmd = [sys.executable,'-B','-u','run_211904757.py']
        if not args.audit:
            cmd += ['--reproduce','--selection']
        subprocess.run(cmd, cwd=root/'k2', env=env, check=True)
        if not args.audit:
            for path, h in manifest['rebuilt'].items():
                assert digest(root/path) == h, path
            answer['rebuilt'] = manifest['rebuilt']
            expected = BASE/TARGET
            names = {str(p.relative_to(expected)) for p in expected.rglob('*') if p.is_file()}
            for name in names:
                assert digest(expected/name) == digest(root/TARGET/name), name
            answer['unchanged_target_products'] = len(names)
            print('Four light curves and', len(names), 'archived K2 products verified.', flush=True)
            cache = root/'inputs'
            if not args.fresh_followup:
                shutil.copytree(DATA/'external_pixels',cache/'external_pixels')
            report = root/'followup.json'
            cmd = [sys.executable,'-B','-u',str(BASE/'src/epic211_replay.py'),
                   '--all','--cache',str(cache),'--record',str(report)]
            if args.fresh_followup:
                cmd.append('--fetch')
            subprocess.run(cmd, cwd=root, env=env, check=True)
            answer['followup'] = json.loads(report.read_bytes())
            assert len(answer['followup']['outputs']) >= 32
            answer['external_sources'] = 'live' if args.fresh_followup else 'archived'
    answer['classification'] = 'unvalidated candidate'
    if args.record:
        with args.record.open('x') as out:
            json.dump(answer,out,indent=2,sort_keys=True)
            out.write('\n')
    print('Verified', 'input audit' if args.audit else 'transit and follow-up analyses',
          'for EPIC 211904757. Status remains unvalidated.', flush=True)

if __name__ == '__main__':
    main()
