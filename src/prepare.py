"""Detrend SPOC photometry before a blind residual search. Keep independent quality checks."""
from lightcurves import *
from bls import tau
from scipy.ndimage import uniform_filter1d,minimum_filter1d
from functools import lru_cache
import warnings
MINS=1440
ROOT=Path('data/prep')
R=Path('results')
def mad(a):
    return float(1.4826022*np.median(abs(a-np.median(a))))
def delta(t,p,epoch):
    return (t-epoch)-p*np.rint((t-epoch)/p)
@lru_cache(None)
def catalogue():
    v=pd.read_csv(R/'known.csv')
    v=v[v.status.isin(['Planet','CP','KP','PC','CTOI'])&v.pl_orbper.gt(.15)&v.t0.notna()].copy()
    return {k:g.reset_index(drop=True) for k,g in v.groupby('tic')}
def signals(tic):
    return catalogue().get(tic,pd.DataFrame())
def shape_k(t,r,tau1,ratio=1.):
    dur=r.pl_trandur/24.
    if not (.002<dur<.5):dur=tau1*r.pl_orbper**(1/3)
    dur=min(.21*r.pl_orbper,dur)
    return abs(delta(t,r.pl_orbper,r.t0))<dur*.5*ratio
def smooth(z,w,length):
    # symmetric smooth kernel from two boxcars
    n=max(3,int(round(length*720))|1)
    filt=lambda a:uniform_filter1d(uniform_filter1d(a,n,mode='constant'),n,mode='constant')
    den=filt(w)
    y=filt(z*w)/np.maximum(den,1.e-8)
    return y,den
def flatten(t,f,ok,width,omit=None):
    # Robust smooth baseline, ignoring the published transit windows in the fit.
    t=np.asarray(t,'f8');f=np.asarray(f,'f8')
    allowed=ok if omit is None else ok&(~omit)
    base0=np.nanmedian(f[allowed])
    if not np.isfinite(base0) or base0<=0:return f*np.nan,np.zeros(len(f),bool)
    z=np.where(ok,f/base0-1.,0.)
    std=np.clip(mad(np.diff(z)[ok[:-1]&ok[1:]])/np.sqrt(2.),8.e-6,.25)
    w=allowed.astype('f8')
    for i in range(4):
        base,den=smooth(z,w,width*.55)
        valid=ok&(den>.3)
        if i==3:break
        resid=z-base
        scale=max(std,mad(resid[valid])) if valid.any() else std
        u=np.clip(resid/(4.75*scale),-1,1)
        w=allowed*(1-u*u)**2
    # For transit windows use linear interpolation from reliable baseline samples.
    support=(den>.235)&np.isfinite(base)
    if support.sum()<500:return z,np.zeros(len(z),bool)
    incoherent=abs(base)>.45
    base=np.interp(np.arange(len(t)),np.flatnonzero(support),base[support])
    y=(z-base)/(1+base)
    enough=uniform_filter1d(ok.astype(float),125,mode='constant')>.48
    ok=ok&(~incoherent)&enough&(abs(y)<.5)
    # Only clip very isolated excursions if their neighbours are ordinary.
    lone=(abs(y)>7*std)&(abs(np.roll(y,1))<3.4*std)&(abs(np.roll(y,-1))<3.4*std)
    return y,ok&~lone
def binphot(t,y,ok,sec,nbin=6):
    idx=np.flatnonzero(ok)
    if len(idx)<480:return None
    groups=idx//nbin
    n=np.bincount(groups)
    keep=n>=max(1,nbin//2)
    def collect(z):
        return np.bincount(groups,weights=z[idx])[keep]/n[keep]
    tb=collect(t);flux=collect(y)
    noise=mad(flux)
    if not 1.e-6<noise<.2:return None
    ok2=abs(flux)<max(.3,25*noise)
    tb=tb[ok2];flux=flux[ok2]
    # Limit single-point leverage without letting clipped flare wings set the mean.
    flux=np.clip(flux,-9*noise,9*noise)
    return dict(t=tb,y=flux,w=n[keep][ok2]/(nbin*noise**2),sec=np.full(len(tb),sec,dtype='i2'))
def prepare(tic,rad,mass,nbin=6,width=None,mask=True,field='PDCSAP_FLUX',chosen=None,products=None):
    tau1=tau(rad,mass)
    if width is None:width=np.clip(15.*tau1,.62,1.50)
    sig=signals(tic)
    bins=[];metrics=[]
    inputs=((int(f.stem),f) for f in sorted((CURVE/str(tic)).glob('*.npz'))) if products is None else sorted(products.items())
    for sec,f in inputs:
        if chosen is not None and sec not in chosen:continue
        if products is not None:
            t=f['TIME'];raw=f[field].astype(float);quality=f['QUALITY']
        else:
            with np.load(f) as h:
                t=h['TIME'];raw=h[field].astype(float);quality=h['QUALITY']
        ok=(quality==0)&np.isfinite(t+raw)&(raw>0)
        if ok.sum()<800:continue
        blocked=np.zeros(len(t),bool)
        if mask:
            for r in sig.itertuples():
                blocked|=shape_k(t,r,tau1,ratio=1.65)
        if (ok&(~blocked)).sum()<500:continue
        y,m=flatten(t,raw,ok,width,blocked)
        if m.sum()<500:continue
        md=mad(y[m]);info=dict(tic=tic,sec=sec,first=t[m].min(),last=t[m].max(),n=m.sum(),scatter=md,masked=(blocked&m).sum())
        for j,r in enumerate(sig.itertuples()):
            sub=m&shape_k(t,r,tau1,ratio=.78)
            if not sub.any():continue
            info[f'd{j}']=-np.median(y[sub]);info[f'n{j}']=sub.sum()
            info[f'p{j}']=r.pl_orbper
        a=binphot(t,y,m&~blocked,sec,nbin=nbin)
        if a is None:continue
        bins.append(a);metrics.append(info)
    if not bins:raise ValueError(f'no data {tic}')
    z={k:np.hstack([v[k] for v in bins]) for k in bins[0]}
    # Remove a separate weighted mean per observed sector. Deep outliers already clipped.
    for sec in np.unique(z['sec']):
        m=z['sec']==sec
        z['y'][m]-=np.average(z['y'][m],weights=z['w'][m])
    return z,pd.DataFrame(metrics),tau1
def build(r):
    tic=int(r.tic)
    fn=ROOT/(str(tic)+'.npz')
    if fn.exists():return
    files=list((CURVE/str(tic)).glob('*.npz'))
    if len(files)!=int(r.n):raise ValueError(('incomplete',tic,r.n,len(files)))
    z,t,tau1=prepare(tic,r.rad,r.mass)
    t.to_csv(ROOT/(str(tic)+'.csv'),index=False)
    np.savez_compressed(fn,**z,tau1=tau1)
    print(tic,len(files),len(t),len(z['t']),round(tau1,5),np.round(t.scatter.median()*1e6,1),flush=True)
def run(t):
    ROOT.mkdir(exist_ok=True,parents=True)
    catalogue()
    for v in t.itertuples():
        try:build(v)
        except Exception:print(v.tic,'ERROR',flush=True);traceback.print_exc()
if __name__=='__main__':
    t=pd.read_csv(R/(sys.argv[1]+'.csv'))
    run(t.iloc[int(sys.argv[2]):int(sys.argv[3])])

