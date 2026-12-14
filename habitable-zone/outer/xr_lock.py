"""Immutable timing selectors, masks and prior checks. No RV science permission."""
from xr_dates import *
from xr_geometry import geometry
from ro_cross import safeguards
import xr_guard,xr_prior,xr_dict
def lock():
    room()
    if LOCK.exists()or DATE.exists()or(XR/'allocation.json').exists():raise ValueError('advanced')
    schedule=plan()
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('external masks')
    if [len(read(XR/q))for q in ['guard.csv','intersections.csv','history.csv.gz','hits.csv']]!=[192,10,856,20]:raise ValueError('identity searches')
    if any(num(q['minimum'])<=400. or int(q['identity'])for q in read(XR/'last.csv')):raise ValueError('late additions')
    if canonical(geometry())!=read(XR/'conditional.csv'):raise ValueError('projection')
    m=json.loads((XR/'history.json').read_bytes())
    if any(x['matches']for x in m['hn']+m['prior'])or min(x['min_arcsec']for x in m['hn'])<400.:raise ValueError('existing HN')
    if sum(x['n']for x in schedule['scope'])!=sum(x['n']for x in m['labels'])+490:raise ValueError('prior counts')
    if dig(XR/'stars.csv')!='276b698e081e61af5613d00f70c2564319c9d5af84a37fd6f40adf77fc67a803':raise ValueError('identity')
    if any(len(t)==0 for t in safeguards().values()):raise ValueError('calendar guards')
    files={Path(k)for k in ('XR_TIME.md','YR_PLAN.md','ropes/allocation.json','ropes/timing/hd_R.csv','ropes/timing/gj_328.csv','gaps/calendar/records.csv.gz','harpn649/allocation.json','harpn649/late.json','harpn649/dates/guard_D.csv.gz','harpn649/repair/exclusions.csv','harpn649/repair/valid.csv.gz','harpn649/calendar/hn.csv','north/parts.csv','quiet/parts.csv','xm/final_roles.csv.gz','joint1151/withheld.csv','yields/masks/schedule.csv.gz')}
    files.update(f for f in XR.glob('*')if f.is_file()and f.suffix!='.log')
    files.update(Path('.').glob('xr_*.py'))
    for w in list(sys.modules.values()):
        p=getattr(w,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':files.add(Path(p).resolve().relative_to(Path.cwd()))
    for p in files:
        if p.is_symlink()or not p.is_file()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('path '+str(p))
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('unportable '+str(p))
    room();jwrite(LOCK,dict(utc=now(),protection='Only registered dates, IDs, mask labels and historical period identifiers. No new numerical RV, activity or light curves, no imaging.',plan=schedule,files={str(p):dig(p)for p in sorted(files)}))
    verify(dig(LOCK));print(dig(LOCK),len(files),sum(p.stat().st_size for p in files))
if __name__=='__main__':lock()
