"""Targeted visits for a first batch of bright, mostly TOI, hosts."""
from focus_scene import *
from pervisit import BASE as V
from sparse_follow import qlp
from prepare import delta
from concurrent.futures import ThreadPoolExecutor
import gaia
NEW={80682484:'p1',63698669:'p51',28116365:'p50',304142124:'p10',356158613:'p1'}
FFA={80682484:[10],304142124:[36]}
XTRA={63698669:[29.35]}
def define(t):
    k=f'{t}_{NEW[t]}'
    a=json.loads((V/(k+'.json')).read_bytes())
    return SimpleNamespace(t=t,p=a['period'],e=a['epoch'],d=a['hours']/24.,r=a['rad'],mag=a['tmag'],z=a['pdc_ddep'],k=k,secs=[s for s,h in a['sources']])
def meta(t,s,k):
    if k=='tp':h=header(t,s);return h['TSTART'],h['TSTOP']
    v=qlp(t,s)['TIME']
    return float(np.nanmin(v)),float(np.nanmax(v))
def times(h,s,k):
    a,b=meta(h.t,s,k)
    z=h.e+h.p*np.arange(int(np.ceil((a-h.e-.45)/h.p)),int(np.floor((b-h.e+.45)/h.p))+1)
    return z.tolist()
def jobs(t):
    h=define(t);o=[]
    for s in h.secs:
        v=times(h,s,'tp')
        if not v:continue
        o.append((t,s,'tp',v))
    for s in FFA.get(t,[]):
        v=times(h,s,'ffi')
        if v:o.append((t,s,'ffi',v))
    return o
def take(t):
    j=jobs(t)
    try:gettic(t)
    except Exception:traceback.print_exc(limit=2)
    print(t,[(s,k,len(v))for _,s,k,v in j],flush=True)
    for _,s,k,v in j:
        try:
            f=retrieve(t,s,v,span=1.25,k=k)
            print('ok',f,round(f.stat().st_size/1024.**2,1),flush=True)
        except Exception:traceback.print_exc(limit=3)
    for s in [s for _,s,k,v in j if k=='ffi']:
        q=qlp(t,s)
        print('time',s,flush=True)
def models(t):
    for _,s,k,v in jobs(t):
        try:prfgeom(t,s,k);print(t,s,k,'geom',flush=True)
        except Exception:traceback.print_exc(limit=2)
if __name__=='__main__':
    ids=list(map(int,sys.argv[2:]))or list(NEW)
    if sys.argv[1]=='get':
        with ThreadPoolExecutor(2)as pool:list(pool.map(take,ids))
    if sys.argv[1]=='models':
        for t in ids:models(t)

