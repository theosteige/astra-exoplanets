"""Record identifier-only selectors and protect prior reservations before opening individual dates."""
from gp_dates import *
def freeze():
    if LOCK.exists()or DATES.exists():raise ValueError('locked')
    import gp_aliases,gp_catalog,gp_guard,dt_guard
    if any(dig(Path('..')/p)!=h for p,h in GUARDS.items()):raise ValueError('provenance')
    if [len(read(G/q))for q in ('guard.csv','history.csv.gz','hits.csv')]!=[183,856,13]:raise ValueError('coverage')
    if any(num(r['minimum'])<=400. or int(r['identity']) for r in read(G/'last.csv')):raise ValueError('late guard')
    files={Path(k)for k in ('GP_TIME.md','SJ_TIME.md','spjoint/time_lock.json','spjoint/resume.json','spjoint/calendar.csv','spjoint/sources.csv','spjoint/sources_rv.csv','spjoint/public/models.csv.gz','spjoint/public/models.json','spjoint/public/248027247/metadata.json','spjoint/public/248027247/exofop.json','spjoint/claims.json','spjoint/overlap.csv','spjoint/historical.csv','spjoint/counts.csv','spjoint/epochs/optical.json','spjoint/stars.csv','spjoint/epochs/a01.json','spjoint/epochs/a01.csv.gz','spjoint/tces.csv','north/parts.csv','quiet/parts.csv','xm/final_roles.csv.gz','joint1151/withheld.csv','yields/masks/schedule.csv.gz','pairir/calendar.csv','pairir/allocation.json','spirou/allocation.csv.gz','joint1151/potential.csv','novelrv/schedule.csv','neid4/plan/schedule.csv.gz','ohp/audit/record.csv.gz')}
    old=json.loads((SJ/'epochs/optical.json').read_bytes())
    for i,n in {0:61,1:135,2:75,6:49}.items():
        p=SJ/'epochs'/('p%02d.csv.gz'%i)
        if old['files'][i]['output']!=dig(p)or old['files'][i]['names']['Gl849']!=n:raise ValueError('prior dates')
        files.add(p)
    files.update(f for f in G.rglob('*')if f.is_file()and f.suffix!='.log')
    files.update(Path('.').glob('gp_*.py'))
    for mod in list(sys.modules.values()):
        p=getattr(mod,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':files.add(Path(p).resolve().relative_to(Path.cwd()))
    for p in files:
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('scope')
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('path '+str(p))
    jwrite(LOCK,dict(utc=now(),scope='GJ 849 GAPS publication time and identity only. No science.',selectors=requests_only(),files={str(p):dig(p)for p in sorted(files)}))
    verify(dig(LOCK));print(dig(LOCK),sum(f.stat().st_size for f in files))
if __name__=='__main__':freeze()
