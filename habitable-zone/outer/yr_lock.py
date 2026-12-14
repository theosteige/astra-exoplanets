"""Freeze a read-only date and alias audit with all local selectors."""
from yr_dates import *
def create():
    if TL.exists()or DAT.exists():raise ValueError('already frozen')
    import yr_guard,yr_public,yr_neid,yr_schema
    inputs=['YR_TIME.md','north/time/v04.csv','north/time/v04.json','spirou/epochs/previous.csv.gz','spirou/epochs/previous.json','spirou/guard.csv','spirou/allocation.csv.gz','spjoint/calendar.csv','joint725/ir.csv.gz','joint1151/potential.csv','joint1151/withheld.csv','nirps/allocation.csv.gz','nirps/time/prior_ids.csv.gz','north/parts.csv','quiet/parts.csv','xm/final_roles.csv.gz','joint725/dr.csv']
    files=set(map(Path,inputs))
    files.update(f for f in YR.rglob('*')if f.is_file()and not f.name.startswith('.'))
    files.update(Path('.').glob('yr_*.py'));files.update(Path('spjoint/epochs').glob('m??.csv.gz'))
    for m in list(sys.modules.values()):
        f=getattr(m,'__file__',None)
        if f and Path(f).resolve().parent==Path.cwd()and Path(f).suffix=='.py':files.add(Path(f).resolve().relative_to(Path.cwd()))
    for f in files:
        if not f.is_file()or f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or (f.suffix!='.gz' and b'/Us'+b'ers/'in f.read_bytes()):raise ValueError('input '+str(f))
    if dig(Path('north/time/v04.csv'))!=json.loads(Path('north/time/v04.json').read_bytes())['extracted']:raise ValueError('IRD projection')
    if len(read(YR/'priority.csv'))!=7 or [z['n_obs']for z in read('spirou/guard.csv')if z['target_name']=='Gl406']!=['695']:raise ValueError('sample')
    x=selectors()
    jwrite(TL,dict(utc=now(),stage='Metadata only. Times, exposure IDs and instrument labels. All measurements remain closed.',selectors=x,files={str(f):dig(f)for f in sorted(files)}))
    verify(dig(TL));print(dig(TL),len(files),sum(f.stat().st_size for f in files))
if __name__=='__main__':create()
