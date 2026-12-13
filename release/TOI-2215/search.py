"""Unmodified search routine excerpts, exported by src/tic425_release.py.

Set HERE, ROOT and WD to separate temporary working directories before
calling kernel or screen. Provide sector dictionaries to prepare.
"""
import ctypes as ct,os,subprocess
from functools import lru_cache
from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import uniform_filter1d,maximum_filter1d
R=Path(__file__).resolve().parent/'inputs'
CURVE=R
# From src/bls.py
def tau(rad,mass):
    # Central transit of a small planet, circular orbit, approximate chord.
    mass=mass if .03<mass<4 else np.clip(rad,.09,1.6)
    return float(np.clip(.0756*rad/mass**(1./3.),.018,.155))

# From src/prepare.py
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

# From src/sparsegrid.py
BINS=180

NAMES='i j k P z drop chi rank n n3 nsec3 clear peak weak depth n4 n5'.split()

@lru_cache(None)
def kernel():
    src=HERE/'sparsegrid.cpp';lib=src.with_name('sparsegrid_c.so')
    if not lib.is_file() or lib.stat().st_mtime<src.stat().st_mtime:
        tmp=src.with_suffix(f'.{os.getpid()}.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-fPIC','-shared',str(src),'-o',str(tmp)],check=True)
        tmp.replace(lib)
    k=ct.CDLL(str(lib)).sparse
    k.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_double,ct.c_double,ct.c_double,ct.c_int,ct.c_int,ct.c_void_p]
    k.restype=ct.c_int
    return k

# From src/wide_search.py
WIDTHS=[1.2,1.65,2.3,3.25,4.5,6.3,8.9,11.5,13.5]

def tables(tic):
    with np.load(ROOT/f'{tic}.npz') as a:
        t,y,w,ss=[a[v]for v in ['t','y','w','sec']]
        tau=float(a['tau1'])
    bag=[]
    for sec in np.unique(ss):
        m=ss==sec;tt=t[m];f=y[m];wt=w[m]
        if len(f)<50:continue
        assert (np.diff(tt)>0).all()
        rel=tt-tt.mean()
        wn=np.median(wt)
        cs=np.zeros((len(tt)+1,5))
        cs[1:]=np.cumsum(np.c_[wt,rel*wt,rel**2*wt,f*wt,f*rel*wt],axis=0)
        ids=np.arange(round(tt.min()*BINS),round(tt.max()*BINS)+1,dtype=int)
        bag.append((int(sec),tt,wn,cs,ids))
    return bag,tau

def win(tt,wn,cs,ids,hours):
    d=hours/24.
    a,b,c,e,f,g=np.searchsorted(tt,ids[None,:]/BINS+d*np.array([-1.74,-.65,-.45,.45,.65,1.74])[:,None])
    mid=cs[e]-cs[c];side=cs[g]-cs[f]+cs[b]-cs[a]
    n,x,u,y,z=(side+mid).T;v,r,_,m,_=mid.T
    exp=wn*(120.*d)
    valid=(v>.30*exp)&((n-v)>.63*exp)&(e-c>=3)&((g-f)+(b-a)>=6)
    if not valid.any():return
    clear=(b-a>.17*120*d)&(g-f>.17*120*d)
    with np.errstate(all='ignore'):
        xc=u-x*x/n
        bx=r-v*x/n
        info=v-v*v/n-bx*bx/xc
        du=-m+v*y/n+bx*(z-x*y/n)/xc
        zz=du/np.sqrt(info)
    valid&=(info>.053*exp)&np.isfinite(zz)
    if valid.sum()<15:return
    # Allow both correlated residuals and any optimistic time-bin errors.
    scale=max(1.,mad(zz[valid]))
    return ids[valid],zz[valid]/scale,np.sqrt(info[valid])/scale,clear[valid]

def peaks(X,ix,offset,sign,tau,hours,pmin,pmax,nmin):
    m=len(ix)
    if m<2:return
    cap=m*(m-1)//2
    out=np.empty((cap,len(NAMES)))
    k=kernel()(X.ctypes.data,len(X),ix.ctypes.data,m,pmin*BINS,pmax*BINS,float(sign),nmin,cap,out.ctypes.data)
    assert k>=0
    if k==0:return
    # keep the best in each of 12-42, 42-160, and longer.
    o=out[:k];p=o[:,3]/BINS
    retain=[]
    for r in [(p<=42.),(p>42.)&(p<=160.),(p>160.)]:
        q=np.flatnonzero(r)
        if len(q):retain.extend(q[np.argsort(-o[q,7])[:8]])
    o=o[retain]
    return np.c_[o,np.full((len(o),4),[sign,hours,nmin,m])]

def screen(tic):
    f=WD/f'{tic}.npz'
    if f.exists():return
    bag,tau=tables(tic);hits=[]
    if len(bag)>=2:
        offset=min(u[-1][0] for u in bag)
        stop=max(u[-1][-1] for u in bag)
        X=np.zeros((stop-offset+1,4))
        for h in WIDTHS:
            pmin=max(12.,(h/24./(tau*1.78))**3)
            pmax=min(730.,(h/24./(tau*.28))**3)
            if pmin>pmax:continue
            minus=[];plus=[];allids=[]
            size=2*int(np.ceil(.87*h/24.*BINS))+1
            for sec,tt,wn,cs,ind in bag:
                r=win(tt,wn,cs,ind,h)
                if not r:continue
                ids,z,w,c=r;ids=ids-offset;allids.append(ids)
                X[ids,0]=z;X[ids,1]=w;X[ids,2]=c;X[ids,3]=sec
                for sign,arr in [(1,plus),(-1,minus)]:
                    zz=sign*z
                    if zz.max()<=3.:continue
                    q=np.flatnonzero((zz>3.)&(zz>=maximum_filter1d(zz,size)))
                    if len(q):arr.extend(ids[q[np.argsort(-zz[q])[:14]]])
            for sign,arr in [(1,plus),(-1,minus)]:
                if len(arr)<2:continue
                ids=np.asarray(arr,dtype='i4')
                ix=np.sort(ids[np.argsort(-sign*X[ids,0])[:52]])
                for nmin in [2,3]:
                    a=peaks(X,ix,offset,sign,tau,h,pmin,pmax,nmin)
                    if a is not None:hits.append(a)
            for ids in allids:X[ids]=0.
    out=np.empty((0,len(NAMES)+4))
    if hits:
        out=np.vstack(hits);out[:,0:2]+=offset
    # First four columns are absolute template grid indices, cycle divisor, and grid spacing.
    tmp=f.with_suffix('.tmp')
    with tmp.open('wb') as g:np.savez_compressed(g,H=out,tau=tau,nsec=len(bag))
    tmp.replace(f)
    return len(out)

