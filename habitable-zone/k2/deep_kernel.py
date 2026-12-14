"""K2 discovery-only signed profiles with paired reduction differences and FWL projection."""
from functools import lru_cache
import ctypes as ct
from pathlib import Path
import os,subprocess
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter
from imaged_kernel import template
from coherent_data import scale
from search import phase,CAD,mad
import coherent_kernel as dual
import singlefold_kernel as solo
STEP=CAD/4.
WIDTH=(.43,.59,.76,.94,1.15,1.42,1.70)
K=24

def baseline(t,x,span=.69):
    # Two-sided running median, split at gaps longer than half a day.
    q=np.empty(len(t))
    for j in np.split(np.arange(len(t)),np.nonzero(np.diff(t)>.50)[0]+1):
        k=2*int(round(span/CAD))+1
        s=pd.Series(x[j]).rolling(k,center=True,min_periods=1).median().to_numpy()
        q[j]=pd.Series(s).rolling(5,center=True,min_periods=1).mean().to_numpy()
    return q

def clock(t,y):
    if len(t)<100:return 0.,0.
    b=mad(y)
    if not np.isfinite(b)or b<1.e-9:return 0.,0.
    z=np.clip(y,-4.*b,4.*b)
    ls=LombScargle(t,z)
    f,p=ls.autopower(minimum_frequency=.18,maximum_frequency=5.6,samples_per_peak=5,method='fast')
    i=np.argmax(p)
    return (float(f[i]),float(p[i]))if p[i]>.025 else (0.,float(p[i]))

def cleaner(t,f,s,protect=None,mode='full'):
    # Shared common flux plus an antisymmetric channel. If a physical transit
    # passes equally through both upstream reductions, it cancels in f-s.
    ok=np.ones(len(t),bool)if protect is None else np.asarray(protect,bool)
    assert len(t)==len(f)==len(s)and ok.sum()>=200
    def trend(y):
        return np.interp(t,t[ok],baseline(t[ok],y[ok]))
    a=f-trend(f);b=s-trend(s)
    if mode=='fc':return a,[],np.ones(len(t))
    if mode=='ss':return b,[],np.ones(len(t))
    y=.75*a+.25*b
    h=a-b;ds=max(12.,mad(h[ok]));fs=max(12.,mad(y[ok]))
    h=np.clip(h/ds,-12.,12.)
    near=np.diff(t)<1.43*CAD
    X=np.column_stack((np.ones(len(t)),h,np.r_[0.,h[:-1]*near],np.r_[h[1:]*near,0.]))
    # Leave disjoint 1.9-day blocks out of the harmonic and difference fit.
    fold=(np.floor((t-t[0])/1.9).astype(int)%5)
    pred=np.zeros(len(y))
    model=[]
    for k in range(5):
        test=fold==k;use=~test&ok
        if use.sum()<100:continue
        x=X.copy()
        freq,pwr=clock(t[use],y[use])if mode=='full' else (0.,0.)
        if freq:
            angle=2.*np.pi*freq*(t-t[0])
            x=np.column_stack((x,*[g(i*angle)for i in (1,2,3)for g in (np.sin,np.cos)]))
        subset=x[use];obs=y[use]/fs
        w=1./(1.+(obs/4.)**4)
        for _ in range(5):
            P=subset.T*w
            beta=np.linalg.solve(P@subset+np.eye(subset.shape[1])*1.e-3*sum(w),P@obs)
            beta[1:4]=np.clip(beta[1:4],-.7*ds/fs,.7*ds/fs)
            eps=obs-subset@beta
            w=1./(1.+(eps/max(.8,2.8*mad(eps)))**4)
        pred[test]=x[test]@beta*fs
        model.append(dict(fold=k,use=use.sum(),freq=freq,power=pwr,difference_sigma=ds,
                 common_sigma=fs,offset_ppm=beta[0]*fs,beta=beta[1]*fs/ds,lag=beta[2]*fs/ds,lead=beta[3]*fs/ds))
    out=y-pred
    return out-trend(out),model,1./(1.+(h/4.8)**4)

def build(raw,mode='full',inject=None,protect=None):
    f=raw.f.copy();s=raw.s.copy();t=raw.t
    if inject is not None:
        p,e,d,dep=inject;h=template(t,p,e,d,CAD)
        f-=dep*h;s-=.89*dep*h
    y,par,w=cleaner(t,f,s,protect,mode)
    use=np.ones(len(t),bool)if protect is None else protect
    med=np.median(y[use]);y=y-med
    sig=max(scale(t[use],y[use]),.78*mad(y[use]),9.)
    near=np.diff(t[use])<1.42*CAD
    c=np.clip(y[use],-3.*sig,3.*sig)
    rho=np.mean(c[:-1][near]*c[1:][near])/max(1.e-8,np.mean(c*c))if near.any()else 0.
    rho=float(np.clip(rho,-.10,.50))
    # Robust location scale before dynamic event-level clipping.
    scatter=max(9.,min(1.3*sig,max(mad(y[use]),scale(t[use],y[use]))))
    arr=np.ascontiguousarray(np.column_stack((t,np.clip(y,-12.*scatter,12.*scatter),w)))
    return NS(raw=raw,t=t,y=y,sig=scatter,rho=rho,w=w,arr=arr,par=par,c=raw.c)

@lru_cache()
def compiler():
    src=Path(__file__).with_name('deep_profile.cpp')
    lib=Path('tmp/deep/profile.so').resolve()
    lib.parent.mkdir(parents=True,exist_ok=True)
    subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-fPIC','-shared',str(src),'-o',str(lib)],check=True)
    fun=ct.CDLL(str(lib)).deep_profile
    v,i,x=ct.c_void_p,ct.c_int,ct.c_double
    fun.argtypes=[v,i,x,x,i,x,x,x,x,v];fun.restype=i
    return fun

def profile(a,d):
    t=a.t;n=int(round(np.ptp(t)/STEP))+1
    buf=np.zeros((n,2),float)
    code=compiler()(a.arr.ctypes.data,len(t),t[0],STEP,n,d,CAD,a.sig,a.rho,buf.ctypes.data)
    assert code==1 and np.isfinite(buf).all()
    k=buf[:,1]>0.
    if k.sum()<120:return
    z=buf[k,0]
    sigma=np.clip(mad(z),.98,2.5)
    buf/=sigma;buf[:,0]=np.clip(buf[:,0],-8.,8.)
    return buf,t[0]+.5*STEP*(n-1),float(sigma),k.sum()

def fold(observed,r):
    camps=tuple(sorted(observed));assert camps==r.train
    double=len(camps)==2
    assert not double or camps==(5,18)
    control=r.role=='positive_control'
    lo=1.24 if control else max(2.55,.90*r.prv)
    hi=min(68. if double else .497*np.ptp(observed[camps[0]].t),1.05*r.pem)
    widths=(.26,.34)+WIDTH if control else WIDTH
    hits=[];grids=[];used=set()
    for w in widths:
        d=max(1.27*CAD,w*r.dur_h/24.)
        if d in used:continue
        used.add(d)
        p1=max(lo,r.prg*(d*24./(r.dur_h*1.42))**3)
        p2=min(hi,r.prg*(d*24./(r.dur_h*.31))**3)
        if p1>=p2:continue
        out=[profile(observed[c],d)for c in camps]
        if any(x is None for x in out):continue
        fields=dual.FIELDS if double else solo.KEYS
        buf=np.zeros((K*(4 if double else 2),len(fields)),float)
        counts=np.zeros(3,float)
        u,tu=out[0][:2]
        if double:
            v,tv=out[1][:2]
            ok=dual.kernel()(u.ctypes.data,len(u),tu,v.ctypes.data,len(v),tv,STEP,d,p1,p2,K,buf.ctypes.data,counts.ctypes.data)
        else:
            ok=solo.kernel()(u.ctypes.data,len(u),observed[camps[0]].t[0],STEP,d,p1,p2,K,buf.ctypes.data,counts.ctypes.data)
        assert ok==1
        grids.append(dict(duration=d,low=p1,high=p2,long_gap=double,periods=int(counts[0]),phases_or_pairs=int(counts[1]),
              eligible=int(counts[2]),kept=int(sum(buf[:,0]>0)),sigma_a=out[0][2],sigma_b=out[-1][2],n_a=out[0][3],n_b=out[-1][3]))
        for row in buf[buf[:,0]>0]:
            v=dict(zip(fields,row))
            for key in ('sign','n','cycles','strong'):v[key]=int(v[key])
            p=v['period'];e=v['epoch']
            if v['n']<3:continue
            yr=observed[camps[0]].t[0];end=observed[camps[-1]].t[-1]
            v.update(first=e+np.ceil((yr-e)/p)*p,last=e+np.floor((end-e)/p)*p,
                   duration_ratio=d*24./r.dur_h/(p/r.prg)**(1./3.),radius=r.r*109.076*np.sqrt(v['depth']*1.e-6))
            hits.append(v)
    selected=[]
    for sign in (1,-1):
        keep=[]
        for v in sorted(hits,key=lambda u:-u['rating']):
            if v['sign']!=sign:continue
            if any((dual.same if double else solo.same)(v,g)for g in keep):continue
            v['rank']=len(keep)+1;keep.append(v)
            if len(keep)==K:break
        selected.extend(keep)
    return selected,grids
