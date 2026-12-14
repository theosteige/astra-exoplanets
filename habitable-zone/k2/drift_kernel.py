"""Single-threaded, time-excluded position decorrelation for two-visit K2 screening."""
from pathlib import Path
from types import SimpleNamespace as NS
import os,subprocess,ctypes as ct
from functools import lru_cache
import numpy as np
import pandas as pd
from imaged_kernel import prepare,phase,template,mad,CAD


SCALES={'main':(3.5,.031,.00682,.26),'single':(3.5,.031,.00682,.26),'wide':(2.,.045,.00990,.26),'tight':(6.,.022,.00484,.26)}


@lru_cache()
def compiled():
    path=Path('tmp/drift/position.so').resolve()
    path.parent.mkdir(exist_ok=True,parents=True)
    file=Path(__file__).with_name('drift_kernel.cpp')
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-Wall','-fPIC','-shared',str(file),'-o',str(path)],check=True)
    f=ct.CDLL(str(path)).surface
    f.argtypes=[ct.c_void_p,ct.c_int]+[ct.c_double]*4+[ct.c_void_p]
    f.restype=ct.c_int
    return f


def mask(t,windows,public=True):
    good=np.ones(len(t),bool)
    for w in windows:
        if w.role=='catalog' and not public:continue
        phase_d=phase(t,w.period,w.epoch)if np.isfinite(w.period)else t-w.epoch
        guard=.88 if w.role=='catalog'else .70
        good&=abs(phase_d)>guard*w.duration+.5*CAD
    return good


def observables(k,c,raw,windows):
    t,x,y,z,p,q=[raw[s].astype(float)for s in ('TIME','POS_CORR1','POS_CORR2','SAP_FLUX','PDCSAP_FLUX','SAP_QUALITY')]
    good=np.isfinite(t+x+y+z)&(q==0)&(z>0.)
    t,x,y,z,p=[s[good]for s in (t,x,y,z,p)]
    if len(t)<230:return None
    assert np.all(np.diff(t)>0.)
    # Compute pointing principal axes from the recorded position corrections only.
    loc=np.column_stack([x,y])
    center=np.median(loc,axis=0)
    quiet=np.hypot(*(loc-center).T)<1.7
    if quiet.sum()<230:return None
    _,vec=np.linalg.eigh(np.cov(loc[quiet].T))
    u,v=((loc-center)@vec[:,::-1]).T
    training=mask(t,windows,True)&quiet
    valid=mask(t,windows,False)&quiet
    if training.sum()<200:return None
    return NS(epic=k,camp=c,t=t,x=x,y=y,sap=z,pdc=p,u=u,v=v,training=training,valid=valid)


def slow(t,arr,fit,quiet):
    # Estimate rotational variability from the first-pass residual.
    # Interpolate short missing ranges, leaving over 1 d gaps unbridged.
    resid=arr[:,1]-fit[:,4]
    ok=quiet&np.isfinite(resid)&(fit[:,1]>=8.)&(fit[:,3]<=1.6)
    if ok.sum()<140:return np.zeros(len(t))
    grid=np.rint((t-t[0])/CAD).astype(int)
    assert np.all(np.diff(grid)>0)
    dense=np.full(grid[-1]+1,np.nan)
    dense[grid[ok]]=resid[ok]
    est=pd.Series(dense).rolling(19,center=True,min_periods=5).median()
    est=est.rolling(7,center=True,min_periods=2).mean().interpolate(limit=24,limit_direction='both').fillna(0.)
    return np.clip(est.to_numpy()[grid],-.1,.1)


def series(s,flavor='main',control=False,inject=None):
    if s is None:return None
    keep=(s.valid if control else s.training).copy()
    t=s.t
    if inject is None:factor=1.
    else:
        p,e,d,amp=inject
        factor=1.-amp*1.e-6*template(t,p,e,d,CAD)
        assert np.min(factor)>0.
    if flavor=='pdc':
        y=s.pdc*factor
        keep&=np.isfinite(y)&(y>0.)
        if sum(keep)<170:return None
        a=(y/np.median(y[keep])-1.)*1.e6
        n=np.ones(len(y));sig=n.copy();distance=0.*n
    else:
        ns=np.median(s.sap[s.training])
        arr=np.ascontiguousarray(np.column_stack((t,np.log(s.sap*factor/ns),s.u,s.v,s.training)),float)
        out=np.full((len(t),5),np.nan)
        nvalid=compiled()(arr.ctypes.data,len(arr),*SCALES[flavor],out.ctypes.data)
        if flavor in ('main','wide'):
            arr[:,1]-=slow(t,arr,out,s.training)
            out2=np.full_like(out,np.nan)
            nvalid=compiled()(arr.ctypes.data,len(arr),*SCALES[flavor],out2.ctypes.data)
            a,n,sig,distance,baseline=out2.T
            a=np.expm1(np.log(s.sap*factor/ns)-baseline)*1.e6
        else:
            a,n,sig,distance,baseline=out.T
        assert nvalid==np.isfinite(a).sum()
        keep&=np.isfinite(a)&(n>=8.)&(distance<=1.75)&(sig<=max(2500.,5.*np.nanmedian(sig)))
    if keep.sum()<190:return None
    clean=prepare(t[keep],a[keep],CAD)
    if clean is None:return None
    loc=np.searchsorted(t,clean.t)
    assert (t[loc]==clean.t).all()
    clean.u=s.u[loc];clean.v=s.v[loc]
    clean.neff=n[loc];clean.extrap=distance[loc]
    clean.surf_sig=sig[loc]
    clean.masked=int((~s.training&s.valid).sum())
    clean.input=len(s.t)
    clean.fraction=len(clean.t)/len(t)
    clean.sigma_roll=float(np.nanmedian(sig))
    return clean
