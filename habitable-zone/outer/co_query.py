"""Public Phase 3 CORALIE metadata. No individual times, product IDs, spectra or velocities."""
from nv_base import *
C=Path('coralie')
TAP='https://archive.eso.org/tap_obs/sync'
def query(q,limit=5000,timeout=65):
    m,b=get(TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC=str(limit)),timeout)
    if m.get('status')==429:raise RuntimeError('rate limit')
    if m.get('status')!=200 or not b.strip() or b.strip()[:1]==b'<':
        print('TAP error',m.get('status'),b[:110]);return m,[]
    v=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    a=[{k.lower():val for k,val in z.items()}for z in v]
    if len(a)>=limit:raise ValueError('truncated')
    return m,a
def derived(tag,q):
    C.mkdir(exist_ok=True)
    f=C/(tag+'.csv');h=f.with_suffix('.json')
    if f.is_file():
        if dig(f)!=json.loads(h.read_bytes())['extracted']:raise ValueError('archived table')
        return read(f)
    if h.exists():raise ValueError('prior failure')
    meta,a=query(q)
    if a:write(f,a);meta.update(extracted=dig(f))
    jwrite(h,meta);return a
def run():
    q="SELECT instrument_name,dp_cat,dp_type,obs_collection,count(*) as n FROM ivoa.ObsCore WHERE instrument_name like 'CORALIE%' GROUP BY instrument_name,dp_cat,dp_type,obs_collection"
    if not (C/'classes.json').exists():derived('classes',q)
    q=q.replace('dp_cat,dp_type','dataproduct_type,calib_level')
    print(derived('categories',q)[:8],flush=True)
if __name__=='__main__':run()
