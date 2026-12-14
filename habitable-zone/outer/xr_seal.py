"""Freeze discovery labels, mocks and exact science gates before extraction."""
from xr_mock import *
def freeze():
    if BASE.exists()or PILOT.exists()or OBS.exists()or RESULT.exists()or CONF.exists():raise ValueError('advanced')
    checkspace();s=selection()
    for k,h in GUARDS.items():
        if dig(Path('..')/k)!=h:raise ValueError('external drift')
    if canonical(prior_grid())!=read(MOCK/'mask.csv.gz'):raise ValueError('veto calibration')
    if len(read(MOCK/'paired.csv'))!=64 or len(read(MOCK/'full.csv'))<4 or len(read(MOCK/'masked.csv'))<4:raise ValueError('mock')
    p=json.loads(LOCK.read_bytes());files={Path(k)for k in p['files']}|{LOCK,Path('XR_PLAN.md')}
    files.update(w for folder in (DATE,CAL,OUT,MOCK)for w in folder.iterdir()if w.is_file()and w.suffix in ('.csv','.gz','.json'))
    files.update(Path('.').glob('xr_*.py'))
    for w in list(sys.modules.values()):
        path=getattr(w,'__file__',None)
        if path and Path(path).resolve().parent==Path.cwd()and Path(path).suffix=='.py':files.add(Path(path).resolve().relative_to(Path.cwd()))
    for file in files:
        if file.is_symlink()or not file.is_file()or not file.resolve().is_relative_to(Path.cwd()):raise ValueError('location '+str(file))
        b=gzip.decompress(file.read_bytes()) if file.suffix=='.gz'else file.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('unportable '+str(file))
    checkspace();jwrite(BASE,dict(utc=now(),scope=s,protection='Use identity-only preflight first. No velocities before separate seal verified. Discovery only. No HARPS-N, companion, test or excluded-row measurements.',files={str(x):dig(x)for x in sorted(files)}))
    check(dig(BASE));print(dig(BASE),len(files),sum(x.stat().st_size for x in files))
if __name__=='__main__':freeze()
