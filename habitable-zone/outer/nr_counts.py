"""Public-only ESO instrument census, grouped counts, spans and positions. No individual observations."""
from co_query import query
from nv_base import *
N=Path('nirps')
STRICT="obs_release_date IS NOT NULL AND obs_release_date<='2026-12-13'"
def lock():
    if (N/'time_lock.json').exists():raise FileExistsError
    N.mkdir(exist_ok=True)
def getgroup(name,q):
    lock()
    if ' AND '+STRICT not in q or ' GROUP BY 'not in q or 'count('not in q.lower():raise ValueError('not a strict public aggregate')
    f=N/(name+'.csv');m=N/(name+'.json')
    if m.is_file():
        info=json.loads(m.read_bytes())
        if f.is_file()and info['extracted']==dig(f)and info['sql']==q:return read(f)
        raise ValueError('query previously attempted')
    d,a=query(q,limit=12000)
    if a:write(f,a);d.update(extracted=dig(f))
    jwrite(m,dict(d,sql=q));return a
def categories():
    col='instrument_name,dataproduct_type,calib_level,obs_collection'
    a=getgroup('categories',"SELECT "+col+",count(*) as n FROM ivoa.ObsCore WHERE instrument_name LIKE 'NIRPS%' AND "+STRICT+" GROUP BY "+col)
    print(a[:5])
if __name__=='__main__':categories()
