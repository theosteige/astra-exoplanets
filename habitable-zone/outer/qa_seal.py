"""Register Gl 725 A optical discovery and the previous infrared calibration subset."""
from qa_sim import *
def lock():
    if AL.exists()or D.exists():raise ValueError('existing science stage')
    scope_d=scope()
    if simulate()!=json.loads((QA/'dryrun.json').read_bytes()):raise ValueError('mock drift')
    files={Path(z)for z in json.loads(TL.read_bytes())['files']}
    files.update(Path('.').glob('qa_*.py'))
    files.update({Path('QA_PLAN.md'),Path('quiet/discovery/q05.csv'),Path('quiet/recovery.csv'),Path('quiet/tables.csv'),Path('north/tables.csv'),Path('north/parts.csv'),Path('g687/nightly.csv.gz'),Path('qr_prior.py'),Path('spirou/prior_files.csv'),Path('spirou/allocation.csv.gz')})
    files.update(f for f in QA.rglob('*')if f.is_file()and not f.name.startswith('.'))
    files.update(DST.glob('m*.csv.gz'));files.update(DST.glob('m*.json'))
    for m in list(sys.modules.values()):
        name=getattr(m,'__file__',None)
        if not name:continue
        p=Path(name).resolve()
        if p.parent==Path.cwd()and p.suffix=='.py':files.add(p.relative_to(Path.cwd()))
    for p in files:
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or (p.suffix!='.gz'and b'/Us'+b'ers/'in p.read_bytes()):raise ValueError('private path '+str(p))
    plan=dict(utc=now(),scope=scope_d,timing=AUTH,policy='Gl 725 A spent SOPHIE 84 rows, DR1 55, IR 204, public imaging 2. No B, other records, new velocities, reserve or test data.',files={str(f):dig(f)for f in sorted(files)})
    jwrite(AL,plan);verify(dig(AL))
    print(dig(AL),len(files),sum(p.stat().st_size for p in files))
if __name__=='__main__':lock()
