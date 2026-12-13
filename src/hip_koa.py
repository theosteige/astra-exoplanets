"""Inventory public Keck Observatory Archive HIRES products on HIP 8152.
Only use archive-documented public interfaces. No proprietary data.
"""
from hip_spectra import *
from hip_rv import OUT
KODIR=SP/'hires'
KODIR.mkdir(exist_ok=True)
KOA='https://koa.ipac.caltech.edu/cgi-bin/'
def meta():
    fields='koaid,filehand,instrume,date_obs,utdatetime,progid,koaimtyp,airmass,echangl,xdangl,xdispers,binning,deckname,exptime,iodin,propint,targname'
    q=adql('koa','hires_extracts',f"SELECT TOP 180 {fields} FROM koa_hires WHERE targname='HIP8152' AND koaimtyp='object' AND exptime>5 ORDER BY utdatetime")
    if q is None:raise RuntimeError('No response')
    assert len(q)>80
    z=q[q.iodin=='T'].reset_index(drop=True)
    a=pd.read_csv(OUT/'rv.csv')
    ref=a[a.inst=='HIRES']
    assert len(z)==len(ref)==94
    assert list(ref.date)==list(z.date_obs.str[:10])
    return z
def lev1(r):
    f=KODIR/(r.koaid+'.l1')
    if f.exists():return f.read_bytes()
    q=dict(instrument='HIRES',koaid=r.koaid,filehand=r.filehand)
    v=requests.get(KOA+'KoaAPI/nph-getL1list',params=q,timeout=(12,65))
    if v.ok and len(v.content)>25 and v.content[:1]!=b'<':
        save(f,v.content)
        save(f.with_suffix('.l1.json'),json.dumps(dict(url=v.url,time=time.time(),sha256=sha(v.content)),indent=1).encode())
    return v.content
if __name__=='__main__':
    v=meta()
    print(len(v),v.groupby(['binning','deckname','xdispers']).size())
    for i in [0,75,93]:
        print(v.iloc[i].koaid,repr(lev1(v.iloc[i])[:480]),flush=True)

def products(r):
    w=json.loads(lev1(r))
    assert w['input']['koaid']==r.koaid
    if 'result' not in w or int(w['result'].get('nlev1file','0'))==0:return {}
    a=w['result']
    return {n:a['lev1subdir_prefix']+'/'+p['subdir']+'/'+n for p in a['data'] for n in p['lev1files']}
def product(r,ccd=1,what='Flux'):
    name=r.koaid[:-5]+f'_{ccd}_'+what+'.fits.gz'
    f=KODIR/name
    if f.exists():return f
    tab=products(r)
    if name not in tab:return
    q=dict(instrument='HIRES',koaid=r.koaid,filehand=tab[name])
    url=KOA+'KoaAPI/nph-dnloadL1data'
    from urllib.parse import urlencode
    def check(buf):
        if buf[:2]==bytes([31,139]):buf=gzip.decompress(buf)
        return buf[:6]==b'SIMPLE' and len(buf)%2880==0
    document(url+'?'+urlencode(q,safe='/'),f,check)
    return f
def batchwhat(v,ccd=1,what='Flux'):
    def fetch(j):
        r=v.iloc[j]
        f=product(r,ccd,what)
        if not f:print('unavailable',j,r.koaid,flush=True);return
        with fits.open(f) as h:
            print('ok',j,r.koaid,f.stat().st_size,len(h),h[0].data.shape if h[0].data is not None else -1,flush=True)
    jobs=parallel(fetch,list(range(len(v))),2)
    print('failed',jobs,flush=True)
