"""Shared symmetric normalization, short-period cleaning and camera reference projection."""
import numpy as np
from dataclasses import dataclass,replace
from functools import lru_cache
from pathlib import Path
import scipy.fft as fft
import json,math
def mad(x):
    return 1.482602218505602*np.median(abs(x-np.median(x)))
def white(y):
    return mad(np.diff(y))/np.sqrt(2)
@dataclass
class Curve:
    sec:int
    time:np.ndarray
    y:np.ndarray
    dt:float
    sig:float
    cam:int=0
    ccd:int=0
    product:str='TGLC'
    opt:float=0.
    bank:int=0
    corrected:bool=False
    periodic:bool=False
    freq:float=0.
    power:float=0.
    def sign(self,n):
        return replace(self,y=self.y*n)
def base(sec,u,cam,ccd,kind='combo'):
    t=u['t']
    if len(t)<200:return
    if 'y' in u.dtype.names:
        x=u['y'].astype('f8');ok=np.isfinite(t)&np.isfinite(x);product='TARS';opt=0.
    else:
        qa=(u['f']==0)&np.isfinite(t)
        a=u['a'].astype('f8');p=u['p'].astype('f8')
        aa=np.isfinite(a)&qa;pp=np.isfinite(p)&qa
        if max(aa.sum(),pp.sum())<200:return
        if kind=='ap' or (kind!='psf'and pp.sum()<.82*aa.sum()):x=a;ok=aa;opt=0.
        elif kind=='psf' or aa.sum()<.82*pp.sum():x=p;ok=pp;opt=1.
        else:
            ok=aa&pp
            if ok.sum()<200:return
            sa=white(a[ok]);sp=white(p[ok]);sd=white(a[ok]-p[ok])
            # Constrain weights to maintain a positive response in both extractions.
            opt=float(np.clip(.5+.5*(sa*sa-sp*sp)/max(sd*sd,1e-14),0.,1.))
            x=(1.-opt)*a+opt*p
        product='TGLC'
    if ok.sum()<200:return
    center=np.median(x[ok])
    if not .5<center<1.5:return
    time=t[ok];y=1.-x[ok]/center
    if not np.all(np.diff(time)>0):return
    dt=np.median(np.diff(time));sig=white(y)
    if not (2.8<dt*1440<31 and 5e-6<sig<.16):return
    y=np.clip(y,-6*sig,6*sig)
    return Curve(sec,time,y,dt,sig,int(cam),int(ccd),product,opt),ok
def project(y,A,sig):
    w=np.ones(len(y))
    A=np.ascontiguousarray(A)
    for rep in range(4):
        B=A.T*w
        coeff=np.linalg.solve(B@A+np.eye(A.shape[1])*1.e-5,B@y)
        pred=A@coeff;resid=y-pred
        w=np.minimum(1.,2.4*sig/np.maximum(np.abs(resid),1e-15))
    gain=(pred@(2*y-pred))/(sig*sig)
    return pred,gain
@lru_cache(maxsize=96)
def reference(sec,cam):
    path=Path('cameras')/f'{sec}_{cam}.npz'
    if not path.exists():return
    with np.load(path)as h:
        return h['t'],h['ok'],h['X'].astype('d'),h['ids'],h['ccd'],h['raw'].astype('d')/20.
def camera(g,curve,ok):
    if curve.product!='TGLC':return curve
    bank=reference(curve.sec,curve.cam)
    if not bank:return curve
    t,usable,X,ids,ccd,raw=bank
    assert g not in ids
    if len(ok)!=len(t)or np.nanstd(curve.time-t[ok])>.25*curve.dt:return curve
    valid=usable[ok]
    if valid.sum()<.7*len(curve.y):return curve
    A=X[ok]
    same=ccd==curve.ccd
    if same.sum()>=10:
        z=np.median(raw[ok][:,same],axis=1)
        A=np.column_stack([A,z/np.maximum(np.std(z),1e-6)])
    A=np.column_stack([np.ones(len(curve.time)),A])
    v=curve.y.copy()
    pred,gain=project(v[valid],A[valid],curve.sig)
    out=replace(curve,bank=len(ids))
    if gain>max(26.,4*A.shape[1]):
        v[valid]-=pred
        sig=max(.75*curve.sig,white(v))
        out=replace(out,y=np.clip(v,-6*sig,6*sig),sig=sig,corrected=True)
    return out
def rapid(c):
    # Work within each season. Long-baseline aliases are later checked in the event table.
    t=c.time-c.time[0];y=c.y-np.mean(c.y)
    k=np.rint(t/c.dt).astype(int);m=fft.next_fast_len(4*(k[-1]+1),real=True)
    f=fft.rfft(np.bincount(k,weights=y),n=m,workers=1)
    df=1./c.dt/m
    i=max(1,int(.37/df));j=int(11.7/df)
    peak=i+np.argmax(np.abs(f[i:j]));strength=np.abs(f[peak])*np.sqrt(2./len(c.time))/c.sig
    out=replace(c,power=float(strength),freq=peak*df)
    if strength<8.1:return out
    kf=np.arange(1,1+min(4,max(1,int(12./(peak*df)))))
    x=2*np.pi*(t-np.mean(t))*peak*df
    modes=np.column_stack([np.cos(x[:,None]*kf),np.sin(x[:,None]*kf)])
    A=np.column_stack([x*0+1,modes,modes[:,0]*(t-np.mean(t))/10,modes[:,len(kf)]*(t-np.mean(t))/10])
    pred,gain=project(c.y,A,c.sig)
    if gain<58:return out
    z=c.y-pred;sig=max(.72*c.sig,white(z))
    return replace(out,y=np.clip(z,-6*sig,6*sig),sig=sig,periodic=True)
def build(g,u,sec,cam,ccd,kind='combo',clean=True):
    result=base(sec,u,cam,ccd,kind)
    if not result:return
    c,ok=result
    if clean:c=rapid(camera(g,c,ok))
    return c
