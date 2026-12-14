"""Finite-cadence competition between a recurrent transit, an impulse and one-sided pulses.

Compare at identical local epochs, timing drifts, durations, baselines and
cadence sets. Nominal log evidence ratios are exploratory selection features.
"""
from types import SimpleNamespace as NS
import numpy as np
from scipy.special import logsumexp
from deep_kernel import CAD,phase,build
from anchored_model import centers,bf,projection,trapezoid
from interlock_score import evidence,score_fixed
DURATION=np.array([.43,.57,.71,.84,.95,1.06,1.21])
SHIFT=np.array([-.40,-.20,0.,.20,.40])
DRIFT=np.array([-.56,-.28,0.,.28,.56])
def grid():
    d,s,t=np.meshgrid(DURATION,SHIFT,DRIFT,indexing='ij')
    # Weight near the transit duration for circular orbits, with a uniform
    # impact parameter distribution and 0.18 log scatter for a timing search.
    u=np.linspace(.002,.975,41)
    a=logsumexp(-.5*(np.log(d[...,None]/np.sqrt(1.-u*u))/.18)**2,axis=-1)-np.log(d)
    a=a-.5*(s/.24)**2-.5*(t/.38)**2
    return *(z.ravel()for z in (d,s,t)),a.ravel()-logsumexp(a)
RAT,OFFSET,DRATE,LOGW=grid()
def models(x,d):
    # Each template has area 0.865 times duration before centering on
    # the actual K2 exposures. First dimensions time and clock, last model.
    a=.865*d
    out=[trapezoid(x,d),(np.abs(x)<.5*CAD)*a/CAD]
    for s in (1.,-1.):
        for tau in (.28*d,.65*d):
            for onset in (-.5*d,-.22*d,0.):
                v=x*s-onset
                out.append(a/CAD*(np.exp(-np.maximum(0.,v-.5*CAD)/tau)-np.exp(-np.maximum(0.,v+.5*CAD)/tau)))
    return np.stack(out,axis=-1)
def duration0(r,v):
    return 1.815*r.r*(v['period']/r.mass)**(1./3.)/24.
def windows(a,r,v):
    raw=a.clean
    p,e,sg=v['period'],v['epoch'],v['sign']
    d0=duration0(r,v)
    dur=d0*RAT
    use=abs(phase(raw.t,p,e))>1.61*d0+CAD
    if use.sum()<500:return
    stream=build(raw,protect=use)
    t=stream.t
    t0=.5*(t[0]+t[-1]);span=t[-1]-t[0]
    for j,tc in centers(t,p,e):
        wing=max(.275,d0*3.95)
        k=abs(t-tc)<wing
        u=t[k]-tc
        if len(u)<14 or min(np.sum(u<-1.33*d0-CAD),np.sum(u>1.33*d0+CAD))<3:continue
        q=projection(u,stream.sig,max(0.,stream.rho))
        off=d0*(OFFSET+DRATE*(tc-t0)/span)
        h=models(u[:,None]-off,dur)
        mat=h.reshape((len(u),-1))
        A=np.maximum(0.,np.sum((q@mat)*mat,axis=0).reshape(h.shape[1:]))
        B=(mat.T@(q@(-sg*stream.y[k]))).reshape(h.shape[1:])
        cover=h[:,:,0].sum(axis=0)/(dur*.865/CAD)
        valid=(cover>=.63)&(np.sum(h[:,:,0]>.025,axis=0)>=2)&(A[:,0]>1.e-15)
        f=a.marked[np.abs(a.marked-tc)<wing]
        if len(f):valid&=(np.min(abs(f[:,None]-tc-off),axis=0)>.5*(dur+CAD))
        # Keep all cadences in every competing likelihood for this window.
        # Partial windows still contribute to contrasts, but are not counted
        # as independent valid recurrences for any promotion rule.
        yield NS(j=j,tc=tc,cover=cover,valid=valid,A=A,B=B)
def integrate(a,r,v):
    samples=list(windows(a,r,v))
    if len(samples)<3:return dict(integrated=False,visited=len(samples),n_local=0),None
    d0=duration0(r,v);t=a.clean.t;span=np.ptp(t);tm=.5*(t[0]+t[-1])
    A,B=(np.stack([getattr(x,q)for x in samples])for q in ('A','B'))
    present=np.stack([x.valid for x in samples])
    w=present.sum(axis=0)>=3
    if not w.any():return dict(integrated=False,visited=len(samples),n_local=len(RAT),n_usable=0),None
    # Same strictly positive half-normal depth prior in all 14 families.
    # Competing duration and clock search volume is included in every sum.
    scale=np.clip((1250./(109.076*r.r))**2,1250.,9000.)
    L=bf(A.sum(axis=0),B.sum(axis=0),scale)+LOGW[:,None]
    L[~w,:]=-np.inf
    X=logsumexp(L,axis=0)
    imp=X[0]-X[1]
    pulse=X[0]-logsumexp(X[2:])+np.log(len(X)-2.)
    index=int(np.argmax(L[:,0]))
    p=v['period']*(1.+d0*DRATE[index]/span)
    e=v['epoch']+d0*(OFFSET[index]+DRATE[index]*(v['epoch']-tm)/span)
    d=d0*RAT[index]
    center=dict(v,period=p,epoch=e,duration=d,
        duration_ratio=d*24./r.dur_h/(p/r.prg)**(1./3.))
    remain=present[:,index]
    aa=A[remain,index,0];bb=B[remain,index,0]
    robust=evidence(bb/np.sqrt(aa),1./np.sqrt(aa),r.r)
    weight=np.exp(L[:,0]-X[0])
    z=bb.sum()/np.sqrt(aa.sum())
    duration_error=d0*np.sqrt(np.sum(weight*(RAT-np.sum(weight*RAT))**2))
    preliminary=bool(imp>=0 and pulse>=0 and X[0]>=5. and z>=4.5 and robust['ln_common']>=5. and robust['ln_less']>.6)
    diag=dict(integrated=True,visited=len(samples),n_local=len(RAT),n_usable=w.sum(),ln_transit=X[0],ln_dt_impulse=imp,
        ln_dt_pulses=pulse,ln_dt_best=X[0]-np.max(X[1:]),p_dt=p,e_dt=e,d_dt=d,d0_dt=d0,d_sigma=duration_error,dt_z=z,dt_n=remain.sum(),
        dt_robust=robust['ln_common'],dt_less=robust['ln_less'],dt_guard=robust['ln_guard'],dt_gate=preliminary)
    return diag,center
def finite(a,r,streams,v):
    q,m=integrate(a,r,v)
    if not q.get('dt_gate',False):
        q['finite_pass']=False
        return q,None,[]
    s,points,peaks,aliases,series=score_fixed(a,r,streams,m)
    # The impulse and pulse competition is the duration-integrated one.
    # All other coverage and stability checks are re-evaluated at its mode.
    checks=bool(s['observed']and s['shape']and s['optimistic']and s['status_pass']
        and s['shape_n']>=3 and s['shape_strong']>=2 and s['shape_z']>=4.0 and s['shape_wing']>=1.6
        and s['protected_drop']>2.75 and s['protected_strong']>=2 and s['protected_z']>4.8
        and s['fc_z']>=3.5 and s['ss_z']>=2. and s['quiet_z']>=3.25 and s['quad_z']>=2.5
        and s['odd_max']<3.5 and s['residue_median']<2.3 and s['residue_strong']<3 and s['secondary_z']<3.5)
    q['dt_confirm']=checks
    q['finite_pass']=bool(checks and s['ln_common']>=6. and s['ln_repeat']>0. and s['ln_less']>1.
                         and s['ln_guard']>=5. and s['ln_mirror']<=1.)
    return q,s,series
