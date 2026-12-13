"""Assess LEO secondary flags while requiring data on both sides of each prediction.
This is an exploratory response to failures in earlier vetting. A first-visit
partial transit can be lost, even when we have reliable native-cadence samples.
"""
import numpy as np
from scipy.signal import fftconvolve
from hip_ffi_sky import *
import hip_ffi_leo as vl
def local(t,f,good,omit,length=.75):
    cad=np.nanmedian(np.diff(t));h=int(np.ceil(length/cad))
    assert np.isfinite(cad)
    # Underlying times may skip portions of an observing block. Split at any
    # jump >1.5 cadences or nonfinite date. No extrapolation between blocks.
    y=np.zeros_like(t)
    keep=np.zeros_like(good)
    ref=np.median(f[good&~omit]);x=np.where(good,f/ref-1.,0.)
    q=np.arange(-h,h+1)*cad/length
    w=np.maximum(0.,1.-abs(q)**3)**3
    kernel=np.array([w,-w*q,w*q*q,w*(q>0.),w*(q<0.)])*cad
    valid=good&~omit
    idx=np.flatnonzero(np.isfinite(t))
    parts=np.split(idx,1+np.flatnonzero(np.diff(t[idx])>1.5*cad))
    for i in parts:
        if sum(valid[i])*cad<.30:continue
        xx=x[i];z=valid[i].astype(float)
        iw=z.copy()
        for k in range(5):
            A,B,C,left,right=fftconvolve(np.broadcast_to(iw,(5,len(iw))),kernel,mode='same',axes=1)
            D1,E=fftconvolve(np.broadcast_to(iw*xx,(2,len(iw))),kernel[:2],mode='same',axes=1)
            det=A*C-B*B
            a=(D1*C-B*E)/np.maximum(det,1.e-12)
            res=xx-a;ok=good[i]&(left>=.08)&(right>=.08)&(A>=.30)&(det>1.e-7)
            base=valid[i]&ok
            if base.sum()<7:break
            sig=robust(res[base])
            alpha=np.minimum(1.,abs(res)/(4.75*max(1.e-10,sig)))
            iw=z*np.where(det>1.e-7,(1.-alpha*alpha)**2,1.)
        if base.sum()<7:continue
        val=np.where(ok,res/np.maximum(.5,1.+a),0.)
        y[i]=val;keep[i]=ok&(abs(val)<.02)
    sig=robust(y[keep&~omit])
    assert sig>0.
    return y,keep,sig
@lru_cache(None)
def tm(s):
    return times(s,load(s))
def run():
    vl.load=lambda s:tm(s)
    vl.times=lambda s,a:a
    for length in [.75,1.25]:
        for name in ['column','simple','ring']:
            lab=f'{name}L{round(length*100)}'
            def source(s,mode,k='pld25',veto='both'):
                return _get(s,name,k,veto)
            vl.getdata=source
            vl.smooth=lambda t,f,good,omit,length=0.,new=length:local(t,f,good,omit,new)
            for body in ['outer','b','c']:
                for v in ['mask','open']:
                    vl.test(lab,'pld25','both',v,body)
    vl.gather()
_get=vl.getdata
if __name__=='__main__':run()
