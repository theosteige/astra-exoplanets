"""SuperWASP DR1 coverage check. Nominal clock from Sectors 33, 98 and 107."""
from field_archives import *
from astropy.io import fits
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy.time import Time
from astropy import units as u,constants as c
T,P=4280.599114,79.03016635
OUT=Path('results/toi2493')
def read():
    h=pd.read_csv(ROOT/'ipac_superwasptimeseries_123664207.csv').iloc[0]
    f=h.sourceid+'.fits'
    url=SERVICES['ipac'].split('TAP')[0]+'data/ETSS/SuperWASP/FITS/DR1/'+h.tile+'/'+f
    b=document(url,ROOT/f,lambda b:b[:6]==b'SIMPLE')
    with fits.open(io.BytesIO(b)) as z:
        if 'info'in sys.argv:
            print([(i.name,i.data.shape if i.data is not None else None) for i in z])
            print(z[1].data.names)
            print({k:z[1].data[k][0] for k in z[1].data.names})
        return pd.DataFrame({k:z[1].data[k].astype(float) for k in z[1].data.names if z[1].data[k].dtype.kind in 'ifu'})
if __name__=='__main__' and 'info'in sys.argv:read()

def prep(field='TAMFLUX2',t0='helio'):
    a=read()
    t=Time(a.TMID.to_numpy()/86400+2453005.5,format='jd',scale='utc')
    # SuperWASP header gives JD_REF, metadata identify HJD. Difference from
    # an uncorrected JD is bounded by the terrestrial light travel time.
    n=SkyCoord(*FIELDS[123664207],unit='deg').cartesian.xyz
    b=get_body_barycentric('sun' if t0=='helio' else 'earth',t).xyz
    u1=t.tdb.jd-2457000+((n@b)/c.c).to_value(u.d)
    f=a[field].to_numpy();e=a[field+'_ERR'].to_numpy()
    m=np.median(f)
    ok=np.isfinite(f+e)&(e>0)&(e/m<.05)&(abs(f/m-1.)<.12)
    return pd.DataFrame(dict(t=u1[ok],day=np.floor(u1[ok]).astype(int),y=(f[ok]/m-1.)*1e6,err=e[ok]/m*1e6))
def score(a,period=P,shift=0.,width=6.05/24.,slope=False):
    d=a.t.to_numpy()-T-shift
    x=d-period*np.rint(d/period)
    tx=np.clip((.5-abs(x)/width)/.06,0.,1.)
    rows=[]
    for n,b in a[tx>0].groupby('day'):
        h=a[a.day==n]
        t=h.t.to_numpy()
        m=tx[h.index.to_numpy()]
        nt=int(np.sum(m>0))
        if nt<4 or len(h)-nt<5:
            rows.append(dict(day=n,n=len(h),nin=nt,depth=np.nan,se=np.nan))
            continue
        mat=np.c_[np.ones(len(h)),-m]
        if slope:mat=np.c_[mat,t-t.mean()]
        y=h.y.to_numpy();e=np.hypot(h.err.to_numpy(),7000.)
        pin=np.linalg.pinv(mat/e[:,None])
        v=pin@(y/e)
        res=y-mat@v
        block=np.floor((t-t.min())*48).astype(int)
        sc=np.linalg.norm(np.bincount(block,weights=pin[1]*res/e))
        se=max(sc,np.linalg.norm(pin[1]))
        rows.append(dict(day=n,n=len(h),nin=nt,depth=v[1],se=se))
    r=pd.DataFrame(rows)
    if r.empty or not np.isfinite(r.depth).any():return r,dict(nin=int(sum(tx>0)),ntest=0,dep=np.nan,err=np.nan)
    w=np.where(np.isfinite(r.se),1./(r.se**2),0.)
    return r,dict(nin=int(sum(tx>0)),ntest=int(np.sum(w>0)),dep=np.nansum(w*r.depth)/w.sum(),err=1./np.sqrt(w.sum()))
def test():
    results=[]
    for field in ['TAMFLUX2','FLUX2']:
        for ref in ['helio','geo']:
            a=prep(field,ref)
            for trend in [False,True]:
                for lab,j,b in [('main',1,0.),('half',1,.5),('third1',1,1./3.),('third2',1,2./3.)]:
                    h,s=score(a,P/j,shift=b*P,slope=trend)
                    results.append(dict(field=field,ref=ref,trend=trend,win=lab,**s))
                    if not trend and ref=='helio' and field=='TAMFLUX2':
                        print(lab,{k:round(v,1)for k,v in s.items()});print(h.round(1).to_string(index=False))
                        h.to_csv(OUT/f'wasp_{lab}.csv',index=False)
    pd.DataFrame(results).to_csv(OUT/'wasp_checks.csv',index=False)
if __name__=='__main__' and 'test'in sys.argv:test()
