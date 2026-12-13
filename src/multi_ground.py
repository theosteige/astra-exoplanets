"""Compare sealed TESS clocks to data from other instruments.

The different reductions of a survey and bands are sensitivity checks only.
Noise is calibrated against actual other phases with the same sampling.
"""
from multi_ext_lock import *
from astropy.coordinates import get_body_barycentric,SkyCoord
from astropy.time import Time
from astropy.io import fits
from astropy import constants as c
from astropy import units as u
from scipy.stats import norm
from types import SimpleNamespace
GROOT=EXT/'photometry';GROOT.mkdir(exist_ok=True)
X=Path('data/focused')
def hjdt(t,hjd):
    a=pd.read_csv(f'results/focused/{t}_neighbors.csv').iloc[0]
    x=np.asarray(hjd)
    grid=np.arange(np.floor(x.min())-1,np.ceil(x.max())+2.)
    n=SkyCoord(a.ra,a.dec,unit='deg').cartesian.xyz
    b=get_body_barycentric('sun',Time(grid,format='jd',scale='utc')).xyz
    shift=np.interp(x,grid,((n@b)/c.c).to_value(u.d))
    return Time(x,format='jd',scale='utc').tdb.jd-2457000.+shift
def table(time,flux,err,label,exp=90.):
    h=pd.DataFrame(dict(t=np.asarray(time)-2457000.,y=np.asarray(flux),e=np.asarray(err),grp=np.asarray(label),dt=exp/86400.))
    return h[(h.y>0.)&(h.e>0.)&np.isfinite(h.t+h.y+h.e)].sort_values('t').reset_index(drop=True)
def sources(t):
    root=X/str(t);sky=root/'sky'
    raw=lambda tag:json.loads(next(sky.glob('*_'+tag+'.json')).read_bytes())
    p=raw('epoch')
    assert p['time_scale']=='tdb'
    a=pd.DataFrame(p['columns'])
    for b in ['g','rp','bp']:
        g=a[a['q_'+b]==0]
        yield 'gaia_'+b,table(g['bjd_tdb_'+b],g[b+'_flux'],g[b+'_flux_err'],['one']*len(g),44.)
    a=pd.DataFrame(raw('lc')['columns'])
    for b in ['g','V']:
        g=a[(a.quality==0)&(a.detected==1)&(a.band==b)]
        if len(g)>15:yield 'asas_'+b,table(g.bjd,g.flux,g.flux_err,g.camera+'_'+g.curve.astype(str),90.)
    file=root/'wasp.fits'
    if file.exists():
        a=fits.getdata(file,1)
        if len(a)>15:
            assert np.all(np.isin(a['FLAG'],[0,32]))
            x=hjdt(t,a['TMID'].astype(float)/86400.+2453005.5)+2457000.
            d=[k[:3]for k in a['IMAGEID']]
            for lab,y in [('wasp','TAMFLUX2'),('wasp_raw','FLUX2')]:
                yield lab,table(x,a[y].astype(float),a[y+'_ERR'].astype(float),d,30.)
    for tag in ['tfa','raw']:
        curves=[]
        for f in (root/'kelt').glob('*_'+tag+'_lc.tbl'):
            x,y,e=np.loadtxt(f,skiprows=15).T[:3]
            fl=10.**(-.4*(y-np.median(y)))
            curves.append(table(x,fl,fl*e*np.log(10.)*.4,[f.stem.split('_')[-3]]*len(x),150.))
        if curves:yield 'kelt_'+tag,pd.concat(curves).sort_values('t').reset_index(drop=True)
def clean(h,t,label,season=True):
    a=h.copy()
    if not label.startswith('gaia')and season:
        a['year']=np.floor((a.t-50.)/365.25).astype(int)
        a['grp']=a.grp+'_'+a.year.astype(str)
    # Keep known transits out of the test, accounting for approximate clock uncertainty.
    a=a[~block(t,a.t.values,1.9)]
    groups=[]
    for key,g in a.groupby('grp'):
        if len(g)<9:continue
        y=g.y.to_numpy();e=g.e.to_numpy();x=g.t.to_numpy()
        mid=np.median(y);y=(y/mid-1.)*1.e6;e=e/mid*1.e6
        s=max(robust(y),.65*np.median(e))
        use=(abs(y)<7.*s)&(e<5.*np.median(e))
        if use.sum()<9:continue
        s=max(robust(y[use]),.65*np.median(e[use]))
        e=np.sqrt(np.maximum(.45*np.median(e[use]),e)**2+max(0.,s**2-np.median(e[use])**2))
        groups.append(dict(x=x[use],y=y[use],e=e[use],dt=g.dt.iat[0]))
    if not groups:return
    x,y,e=[np.hstack([g[k]for g in groups])for k in ['x','y','e']]
    w=e**-2.;order=np.argsort(x)
    unit=np.hstack([np.full(len(g['x']),j)for j,g in enumerate(groups)])
    night=np.floor(x+.12).astype(int);night=np.unique(night,return_inverse=True)[1]
    def remove(z):
        return z-(np.bincount(unit,weights=z*w)/np.bincount(unit,weights=w))[unit]
    return SimpleNamespace(x=x,y=remove(y),e=e,w=w,remove=remove,dt=groups[0]['dt'],nt=night,unit=unit,n=len(x))
def shape(t,p,e,d,dt,m):
    tt=delta(t,p,e)
    good=abs(tt)<.60*d+dt
    z=np.zeros_like(t)
    if good.any():
        z[good]=-transit(tt[good],p,m.k,m.b,d,m.u,m.v,exp=dt,n=5)/m.depth
    return z
def score(h,g,ref):
    z=h.remove(g);k=z*h.w;q=z@k
    n=int((g>.1).sum());ng=len(np.unique(h.nt[g>.1]))
    if q<1e-24:return dict(inside=n,dates=ng,dep=np.nan,se=np.nan,cluster=np.nan,snr=0.,ln=0.)
    d=-(k@h.y)/q
    b=np.bincount(h.nt,weights=k*(h.y+z*d))
    s=q**-.5;c=np.linalg.norm(b)/q
    return dict(inside=n,dates=ng,dep=d,se=s,cluster=c,snr=d/s,ln=q*ref*(d-.5*ref))
def phases(t,rec,raw,label,season=True,ncontrol=256):
    h=clean(raw,t,label,season)
    if h is None:return [],{}
    m=SimpleNamespace(**rec._asdict());d=m.hours/24.;p=m.period;e=m.epoch
    ref=m.depth
    rows=[]
    meta=dict(tic=t,label=label,season=season,mult=m.mult,period=p,ref=ref,n=h.n,noise=robust(h.y),tmin=min(h.x),tmax=max(h.x))
    for i,frac in enumerate(np.arange(ncontrol)/ncontrol):
        g=shape(h.x,p,e+p*frac,d,h.dt,m)
        rows.append(dict(**meta,phase=frac,**score(h,g,ref)))
    z=pd.DataFrame(rows)
    a=z.iloc[0].to_dict()
    good=(z.phase>1.25*d/p)&(z.phase<1.-1.25*d/p)&(z.dates>=1)
    if sum(good)>9:
        a['ncontrol']=int(sum(good));a['rank']=(int(sum(z.snr[good]>=a['snr']))+1)/(sum(good)+1)
        a['z_rms']=np.sqrt(np.mean(z.snr[good]**2))
        a['z_mad']=robust(z.snr[good].values)
        a['uncertainty']=max(a['se'],a['se']*a['z_rms'],a['cluster'])
        a['scaled_z']=a['dep']/a['uncertainty']
        a['scaled_ll']=a['ln']*(a['se']/a['uncertainty'])**2
        a['expected']=ref/a['uncertainty']
    x=predict(t,mult=m.mult,n=360)
    samples=[]
    for r in x.itertuples():
        g=shape(h.x,r.period,r.epoch,r.days,h.dt,r)
        samples.append(score(h,g,r.depth))
    rr=pd.DataFrame(samples)
    a['ln_marg']=logsumexp(rr.ln)-np.log(len(rr));a['pcover']=(rr.dates>0).mean()
    a['med_inside']=rr.inside.median();a['med_dates']=rr.dates.median()
    if 'uncertainty'in a:a['ln_marg_scaled']=logsumexp(rr.ln*(a['se']/a['uncertainty'])**2)-np.log(len(rr))
    return rows,a
def run(ts):
    z=check();out=[];summary=[]
    for t in ts:
        for label,h in sources(t):
            for m in z[z.tic==t].itertuples():
                for s in ([True] if label.startswith('gaia') else [True,False]):
                    r,b=phases(t,m,h,label,season=s)
                    if not b:continue
                    out.extend(r);summary.append(b)
                    if s:print(t,label,m.mult,*np.round([b.get(k,np.nan)for k in ['n','inside','dates','pcover','dep','uncertainty','scaled_z','expected','ln_marg_scaled']],3),flush=True)
        pd.DataFrame(out).to_csv(GROOT/'control.csv',index=False)
        pd.DataFrame(summary).to_csv(GROOT/'sensitivity.csv',index=False)
if __name__=='__main__':run([A,B,J,G])
