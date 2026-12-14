"""Issue the five-star historical-only access file and verify selectors using IDs and times."""
from co_extract import *
def run():
    f=C/'allocation.json'
    if f.exists():raise FileExistsError(f)
    allowed(TIMELOCK);a,b=exposures()
    if len(a)!=12355 or len(b)!=1392:raise ValueError('scope')
    sel=sorted(a,key=lambda x:(x['source'],int(x['record_id'])))
    write(C/'legacy.csv.gz',sel);write(C/'reserve.csv.gz',b)
    files={Path(x)for x in raw(C/'time_lock.json')['files']}
    files.update(Path('.').glob('co_*.py'));files.add(Path('CO_PLAN.md'))
    files.update(f for f in C.rglob('*')if f.is_file()and f.suffix in ('.json','.gz','.csv')and f.name!='.DS_Store')
    d=dict(utc=now(),parent=TIMELOCK,columns=PROJ,files={str(p):dig(p)for p in sorted(files)},role='Only exact existing historical IDs listed in coralie/legacy.csv.gz under their named table, selected by record number and verified by host and date. RVBank 11401 records for the five hosts and CLS 954 records for HD 115617 only. No old raw HARPS, ESO, archives, new measurements, graphics or other products. No access to any of 1392 eligible future test rows in coralie/reserve.csv.gz. One identity and timestamp dry run only before remote verification.')
    jwrite(f,d)
    code=dig(f);identity=projectonly(code,False)
    print(code,len(files),sum(p.stat().st_size for p in files))
    jwrite(C/'dryrun.json',dict(utc=now(),allocation=code,summary=identity))
if __name__=='__main__':run()
