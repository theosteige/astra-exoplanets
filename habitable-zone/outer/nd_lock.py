"""Register exact date projections before any new observations or epoch metadata."""
from nd_dates import *
def seal():
    if TL.exists()or DAT.exists():raise ValueError('already frozen')
    import nd_guard,nd_supplement,nd_public
    files={Path(k)for k in ['ND_TIME.md','KP.md','KP_TIME.md','kpf/hosts.csv','spirou/epochs/previous.csv.gz','spirou/epochs/previous.json','spirou/guard.csv','spirou/allocation.csv.gz','spjoint/calendar.csv','joint725/ir.csv.gz','joint1151/potential.csv','joint1151/withheld.csv','nirps/allocation.csv.gz','nirps/time/prior_ids.csv.gz','north/parts.csv','quiet/parts.csv','xm/final_roles.csv.gz','joint725/dr.csv','yields/masks/schedule.csv.gz','yields/dates/neid.csv.gz','yields/dates/clusters.csv.gz']}
    files.update(f for f in ND.rglob('*')if f.is_file()and f.suffix in ['.csv','.gz','.json','.txt','.md','.log','.origin'])
    files.update(Path('.').glob('nd_*.py'));files.update(Path('spjoint/epochs').glob('m??.csv.gz'))
    for module in list(sys.modules.values()):
        path=getattr(module,'__file__',None)
        if path and Path(path).resolve().parent==Path.cwd() and Path(path).suffix=='.py':files.add(Path(path).resolve().relative_to(Path.cwd()))
    for f in files:
        if not f.is_file()or f.is_symlink()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('scope '+str(f))
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('personal path '+str(f))
    if {x['hostname']for x in read(ND/'stars.csv')}!=set(LOOK)or len(read(ND/'history.csv.gz'))!=856:raise ValueError('roster')
    if len(read(ND/'late.csv'))!=8 or len(read(ND/'guard_cluster.csv'))!=4:raise ValueError('extra guards')
    if any(dig(Path('..')/k)!=h for k,h in GUARD.items()):raise ValueError('previous locks')
    jwrite(TL,dict(utc=now(),stage='Identifiers, coordinates and timing only. No science or exposure quality columns.',selectors=selectors(),files={str(f):dig(f)for f in sorted(files)}))
    verify(dig(TL));print(dig(TL),sum(f.stat().st_size for f in files))
if __name__=='__main__':seal()
