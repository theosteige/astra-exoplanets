"""Create a static inventory permit. Does not acquire exposure dates or measurements."""
from dt_dates import *
def freeze():
    if LOCK.exists()or OUT.exists():raise ValueError('sealed')
    import dt_guard,dt_tables,dt_field,dt_cone,dt_public,dt_spin
    for k,h in GUARDS.items():
        if dig(ROOT/k)!=h:raise ValueError('old guard '+k)
    if not all(float(z['minimum'])>400. and z['identity']==0 for z in dt_guard.extra()):raise ValueError('field')
    if dig(U/'stars.csv')!='847fafadba94d27a65cf03f5cadc201830c3ac3b63b960e3028b7dcf0f4bd087':raise ValueError('role')
    if len(read(U/'guard.csv'))!=175 or len(read(U/'history.csv.gz'))!=856:raise ValueError('inventory')
    if len(read('spirou/allocation.csv.gz'))!=4787 or len(read('joint1151/potential.csv'))!=359:raise ValueError('earlier coverage')
    files={Path(k)for k in ('DT_TIME.md','spirou/groups.csv','spirou/guard.csv','spirou/time_lock.json','spirou/allocation.json','spirou/epochs/previous.csv.gz','spirou/epochs/previous.json','spirou/allocation.csv.gz','spirou/controls.csv.gz','SP.md','SP_PLAN.md','spjoint/time_lock.json','spjoint/resume.json','spjoint/calendar.csv','joint1151/potential.csv','joint1151/allocation.json','joint1151/withheld.csv','JV_PLAN.md','JV_RESULTS.md','novelrv/stars.csv','novelrv/schedule.csv','novelrv/allocation.json','novelrv/confirm.json','novelrv/dates/cadc.csv.gz','novelrv/dates/cadc.json')}
    for suf in ['.csv.gz','.json']:
        files.update(Path('spjoint/epochs').glob('[am]??'+suf))
    files.update(p for p in U.rglob('*')if p.is_file()and p.suffix!='.log')
    files.update(Path('.').glob('dt_*.py'))
    for mod in list(sys.modules.values()):
        p=getattr(mod,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':files.add(Path(p).resolve().relative_to(Path.cwd()))
    for f in files:
        if f.is_symlink()or not f.is_file()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('file '+str(f))
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('path '+str(f))
    jwrite(LOCK,dict(utc=now(),scope='Two SPIRou labels and two optical overlap tables. Dates/IDs only.',selectors=proposals(),files={str(f):dig(f)for f in sorted(files)}))
    verify(dig(LOCK));print(dig(LOCK),sum(f.stat().st_size for f in files))
if __name__=='__main__':freeze()
