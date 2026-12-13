"""Time-series postage stamps on explicitly assigned, unlocked FFI discovery visits.

The auxiliary small and large apertures share photons. For rapid estimates we
remove the image-center time correction, interpolate the Earth's barycentric
position and apply the direction to the moving star. The remaining spacecraft-
to-Earth light time is not modeled here. These are discovery diagnostics.
"""
from hybrid_ffi import *
from astropy.time import Time
from astropy.wcs import WCS
from astropy.coordinates import get_body_barycentric
from astropy import units,constants
from astropy.utils import iers
iers.conf.auto_download=False
ROOT=Path(__file__).resolve().parents[1]
PIX=Path('stamps')
def where(r,mid):
    dt=(mid+2457000-2457389.)/365.25
    return (float((r.ra16+dt*r.pmra/3.6e6/np.cos(np.radians(r.dec16)))%360),float(r.dec16+r.pmdec*dt/3.6e6))
def authorize(folder,tics):
    root=ROOT/'reports'/folder
    a=root/'triggers.json';digest=sha(a)
    assert digest==a.with_suffix('.sha256').read_text().split()[0]
    rec=json.loads(a.read_bytes());s,v=check_inputs()
    for name,h in rec['design'].items():assert sha(Path(name))==h
    d={r.tic:r for r in s[s.tic.isin(tics)].itertuples(index=False)}
    tasks=[]
    for tr in rec['trials']:
        t=tr['tic']
        if t not in tics:continue
        r=d[t]
        allowed=set(tr['ffi_discovery'])
        forbidden=set(tr['ffi_reserved'])|set(map(int,r.sectors.split()))
        assert allowed==set(v.get(t,{})) and not allowed&forbidden
        existing=set()
        if loc(t).is_file():existing={m['SECTOR']for m,*_ in load(t)}
        for sec in sorted(allowed-existing):
            w=v[t][sec]
            assert not w.reserved and w.tic==t and sec==w.sector
            ra,de=where(r,w.midpoint)
            tasks.append(dict(tic=t,sector=sec,ra=ra,dec=de,camera=w.camera,ccd=w.ccd,trigger_sha=digest))
    return root,tasks
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def addtime(t,corr,ra,de):
    tm=t-corr
    g=np.arange(np.nanmin(tm)-1.,np.nanmax(tm)+1.,.09)
    pos=get_body_barycentric('earth',Time(g+2457000.,format='jd',scale='tdb')).xyz
    a,b=np.radians([ra,de]);direction=np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)])
    return tm+np.interp(tm,g,direction@(pos/constants.c).to_value(units.day))
def stamp_name(a):return PIX/f"{a['tic']}_{a['sector']:03d}.npz"
def retrieve(a):
    u=stamp_name(a);u.parent.mkdir(exist_ok=True)
    if u.is_file() and u.with_suffix('.json').is_file():
        h=json.loads(u.with_suffix('.json').read_bytes());assert h['bundle']==sha(u)
        assert all(h[k]==v for k,v in a.items())
        return h
    ra,de,sec=a['ra'],a['dec'],a['sector']
    url=f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.8f}&dec={de:.8f}&x=11&y=11&units=px&sector={sec}'
    started=now()
    q=session().get(url,timeout=(20,145));q.raise_for_status()
    if q.content[:2]!=b'PK':raise IOError('TESSCut returned '+q.text[:120])
    with zipfile.ZipFile(io.BytesIO(q.content))as z:
        assert len(z.namelist())==1
        name=z.namelist()[0];body=z.read(name)
    with fits.open(io.BytesIO(body),memmap=False)as f:
        p=f[0].header;h=f[1].header
        assert all(int(p[k.upper()])==a[k]for k in ['sector','camera','ccd'])
        assert h['TIMESYS']=='TDB' and h['BJDREFI']==2457000 and abs(h['TIMEPIXR']-.5)<1.e-4
        w=WCS(f[2].header,naxis=2)
        cx,cy=map(float,w.world_to_pixel_values(ra,de))
        assert min(cx,cy,10-cx,10-cy)>3.
        vals={k:np.array(f[1].data[k])for k in ['TIME','TIMECORR','QUALITY','FLUX','FLUX_ERR','CADENCENO']}
        vals['btjd']=addtime(vals['TIME'],vals['TIMECORR'],ra,de)
        assert vals['FLUX'].shape[1:]==(11,11)
        stream=io.BytesIO();np.savez_compressed(stream,**vals)
        meta=dict(**a,url=url,product=name,utc=started,finished=now(),sha256=digest(body),zip_sha=digest(q.content),cx=cx,cy=cy,TIMEDEL=h['TIMEDEL'],n=len(vals['TIME']),quality0=int(sum(vals['QUALITY']==0)),correction_s=float(np.nanmedian(vals['btjd']-vals['TIME'])*86400),bundle=digest(stream.getvalue()),payload={k:digest(v.tobytes())for k,v in vals.items()})
        save(u,stream.getvalue());save(u.with_suffix('.json'),json.dumps(meta,indent=2).encode())
    return meta
def flux(h,radius):
    fn=stamp_name(h);assert sha(fn)==h['bundle']
    with np.load(fn)as a:
        t=a['btjd'];q=a['QUALITY'];p=a['FLUX'].astype('d')
    y,x=np.indices((11,11));rho=np.hypot(y-h['cy'],x-h['cx'])
    sky=np.nanmedian(p[:,rho>3.6],axis=1)
    def beam(r):
        w=(rho<r)
        return np.sum(p[:,w],axis=1)-sky*w.sum()
    f=beam(radius);s=beam(2.35)
    ok=(q==0)&np.isfinite(t)&np.isfinite(f+s)&(f>0)&(s>0)
    assert np.all(np.diff(t[ok])>0)
    meta=dict(h,SECTOR=h['sector'],kind='TESSCut',step=round(h['TIMEDEL']*86400))
    return meta,t[ok],f[ok],s[ok],np.full(sum(ok),meta['step'],float)
def loadall(root,tic,radius=1.55):
    rows=json.loads((root/'cut_inputs.json').read_text())
    return [flux(h,radius)for h in rows if h['tic']==tic and 'bundle'in h]
def run(folder,tics):
    root,tasks=authorize(folder,tics)
    cur=root/'cut_inputs.json'
    if cur.exists():
        old=json.loads(cur.read_text())
        assert {t['tic']for t in old}.issubset(tics)
    results=[]
    for a in tasks:
        try:
            z=retrieve(a)
            print(a['tic'],a['sector'],z['n'],z['quality0'],round(z['correction_s'],3),z['sha256'][:12],flush=True)
        except requests.exceptions.RequestException as ex:
            z=dict(**a,error=str(ex),utc=now());print(a['tic'],a['sector'],str(ex)[:145],flush=True)
        results.append(z);save(cur,(json.dumps(results,indent=2)+'\n').encode())
if __name__=='__main__':run(sys.argv[1],set(map(int,sys.argv[2:])))
