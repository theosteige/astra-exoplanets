"""Differential stellar-line velocities from 4 public CHIRON spectra.
All velocities in km/s. Two observing nights only. No absolute zero point,
no orbital solution. Use for binary veto, not a precision mass.
"""
from tic425_fit import *
from astropy.io import fits
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
from astropy.time import Time
from astropy import units as u
from scipy.ndimage import median_filter,gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.signal import correlate
from scipy.optimize import minimize_scalar
from itertools import combinations
from functools import lru_cache
iers.conf.auto_download=False
C=299792.458
star0=SkyCoord(286.0731157,-32.3542822,unit='deg')
ctio=EarthLocation.from_geodetic(-70.8066,-30.169,2200)
FD=Path('data/focused')/str(T)/'fop'
OUT=HOME/'chiron';OUT.mkdir(exist_ok=True)
ATMOS=[(5850.,6000.),(6250.,6350.),(6455.,6610.),(6800.,7050.),(7100.,7460.),(7540.,7730.)]
STELLAR=[(4850.,4876.),(5572.,5585.),(5881.,5908.),(6290.,6310.),(6550.,6579.)]
TELL=[(6866.,6915.),(7592.,7692.)]
@lru_cache(None)
def exposures():
    runs=[]
    for f in sorted(FD.glob('*S-ct*.fits')):
        h=fits.getheader(f);d=fits.getdata(f).astype(float)
        assert h['OBJECT']=='T0425561347' and h['IODCELL']=='OUT' and h['DECKER']=='slicer'
        assert d.shape==(59,3200,2)
        t=Time(h['DATE-OBS'],format='isot',scale='utc',location=ctio)+.5*h['EXPTIME']*u.s
        bt=t.tdb.jd-2457000.+t.light_travel_time(star0).to_value('day')
        bc=star0.radial_velocity_correction(obstime=t).to_value('km/s')
        y=d[:,:,1];w=d[:,:,0];idx=int(f.stem[-4:])
        assert np.all(np.diff(w)>0.)
        runs.append(SimpleNamespace(f=f.name,idx=idx,t=t,bt=bt,bc=bc,logbc=C*np.log1p(bc/C),w=w,y=y,air=h['AIRMASS'],ex=h['EXPTIME']))
    assert len(runs)==4
    return runs
def meta():
    arr=[]
    for i,d in enumerate(exposures()):
        r=dict(exp=i,idx=d.idx,file=d.f,utc=d.t.isot,btjd=d.bt,berv=d.bc,air=d.air,length=d.ex)
        for j in range(3):
            m=body(j)
            phi=(d.bt-m.epoch)/m.period
            r['phase'+str(j)]=phi-np.rint(phi)
            r['RV'+str(j)]=-np.sin(2*np.pi*phi)
            r['RV2x'+str(j)]=-np.sin(np.pi*phi)
        arr.append(r)
    z=pd.DataFrame(arr);z.to_csv(OUT/'epochs.csv',index=False)
    print(z.drop(columns='file').round(5).to_string(index=False))
def region(x,bands):
    m=np.zeros(len(x),bool)
    for a,b in bands:m|=(x>=a)&(x<=b)
    return m
@lru_cache(320)
def order(i,j):
    u=exposures()[i];w=u.w[j];y=u.y[j]
    smooth=median_filter(y,7,mode='nearest')
    ok=np.isfinite(y+w)&(y>-40)&(smooth>1.)
    short=gaussian_filter1d(np.where(ok,y,smooth),2.2)
    ok&=(abs(y-short)<np.maximum(7.*np.sqrt(np.maximum(smooth,2.)+12.),.55*smooth+30.))
    yc=np.interp(w,w[ok],y[ok])
    smooth=gaussian_filter1d(yc,28.,mode='nearest')
    ok&=smooth>max(4.,.24*np.median(smooth))
    f=yc/np.maximum(smooth,1.)-1.
    return SimpleNamespace(x=C*np.log(w),w=w,y=y,f=f,ok=ok,base=smooth)
def order_ccf(i,l,j,mode='star',smooth=1.3):
    a=order(i,j);b=order(l,j)
    D=exposures()[l].logbc-exposures()[i].logbc
    systemic=0. if mode=='telluric' else -D
    if mode=='star' and a.w.min()>6810.:return
    v=(a.w>4580.)&(a.w<6810.)&~region(a.w,ATMOS+STELLAR) if mode=='star'else region(a.w,TELL)
    if v.sum()<400:return
    # Always compare common wavelengths and trim once, before fitting shifts.
    m=.25*(a.x[2:]-a.x[:-2]).mean()*2.
    x=np.arange(max(a.x[0],b.x[0]-systemic)+55.,min(a.x[-1],b.x[-1]-systemic)-55.,m)
    use=np.interp(x,a.x,(v&a.ok)*1.)>.95
    use&=np.interp(x+systemic,b.x,b.ok*1.)>.95
    if use.sum()<400:return
    u=CubicSpline(a.x,gaussian_filter1d(a.f,smooth))(x)
    h=CubicSpline(b.x,gaussian_filter1d(b.f,smooth))
    # Trim flux excursions consistently on both spectra.
    good=use&(abs(u)<1.2)&(abs(h(x+systemic))<1.2)
    if good.sum()<380:return
    x=x[good];u=u[good];u=u-u.mean()
    norm=np.linalg.norm(u)
    def score(z):
        y=h(x+systemic+z);y-=y.mean()
        return (u@y)/(norm*np.linalg.norm(y))
    grid=np.arange(-38.,38.1,1.25)
    kgrid=np.array([score(z)for z in grid]);peak=grid[kgrid.argmax()]
    opt=minimize_scalar(lambda z:-score(z),bounds=(peak-2.,peak+2.),method='bounded',options={'xatol':2.e-5})
    vel=opt.x
    # Use gradients of smoothed profiles with residuals to rank order precision.
    y=h(x+systemic+vel);y-=y.mean()
    dy=h(x+systemic+vel,nu=1)
    err=mad(u-y)/np.sqrt(dy@dy)
    return dict(i=i,l=l,j=j,mode=mode,smooth=smooth,center=np.exp(np.median(x)/C),delta=vel,topo=vel+systemic,berv=D,ccf=-opt.fun,
          peak=peak,n=len(y),err=err,step=m,noise=mad(u-y),vel0=score(0.))
def robust_center(z,indices=None):
    if indices is not None:z=z.iloc[indices]
    a=z.delta.to_numpy()
    init=np.median(a);scale=max(.02,mad(a))
    w=(1./z.err.to_numpy())**2
    w=np.minimum(w,3*np.median(w))
    for _ in range(5):
        b=np.minimum(1.,2.8*scale/np.maximum(.00001,abs(a-init)))**2*w
        init=a@b/b.sum()
    return init
def compare():
    rec=[]
    for i,l in combinations(range(4),2):
        for mode in ['star','telluric']:
            for j in range(59):
                a=order_ccf(i,l,j,mode)
                if a:rec.append(a)
    z=pd.DataFrame(rec);z.to_csv(OUT/'ccf.csv',index=False)
    rng=np.random.default_rng(455671);r=[]
    for (i,l,mode),v in z.groupby(['i','l','mode']):
        if mode=='telluric':
            print(mode,i,l,np.round(v[['j','delta','ccf']].values,3).tolist(),flush=True)
            continue
        for cut,w in [('main',v),('blue',v[v.center<5500]),('red',v[v.center>=5500])]:
            ok=w[w.ccf>.29]
            if len(ok)<3:continue
            u=robust_center(ok)
            r.append(dict(i=i,l=l,cut=cut,n=len(w),used=len(ok),delta=u,mean=ok.delta.mean(),median=ok.delta.median(),
                spread=mad(ok.delta),err=mad(ok.delta)/np.sqrt(len(ok)),corr=ok.ccf.median()))
    b=pd.DataFrame(r)
    b.to_csv(OUT/'ccf_by_pair.csv',index=False)
    print(b.round(5).to_string(index=False),flush=True)
    x=z[(z.l==3)&(z['mode']=='star')&(z.ccf>.29)].groupby('j')[['delta','err','ccf','center']].mean()
    u=robust_center(x)
    bt=np.array([robust_center(x,rng.integers(len(x),size=len(x)))for i in range(1500)])
    print('2023 - 2021',len(x),np.round([u,x.delta.median(),mad(x.delta),*np.percentile(bt,[2.5,16,50,84,97.5])],5),flush=True)
    pd.DataFrame({'delta':bt}).to_csv(OUT/'orderboot.csv',index=False)
if __name__=='__main__':meta();compare()
