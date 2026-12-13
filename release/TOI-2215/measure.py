"""Discovery-stage functions exported by src/tic425_release.py.

This portable loader supplies the exact measured exposure columns, metadata
and pre-holdout model draws used below. The wrapper excludes the survey's
network, plotting and other target code.
"""
from pathlib import Path
from types import SimpleNamespace
from copy import copy
from functools import lru_cache
import json
import numpy as np,pandas as pd
from scipy.special import logsumexp,softmax
from scipy.linalg import solve_triangular
from celerite2 import terms,GaussianProcess,driver
import setuptools,batman
from search import delta,signals
A=Path(__file__).resolve().parent/'inputs'
metadata=json.loads((A/'sources.json').read_text())
models0=json.loads((A/'clocks.json').read_text())
def body(j):
    return SimpleNamespace(**models0[j])
@lru_cache(None)
def lc(t,s,mode='pdc'):
    assert t==T
    h=metadata[str(s)]
    with np.load(A/h['file']) as d: a=dict(d)
    field='SAP_FLUX' if mode=='sap' else h['corrected']
    x=a['TIME'].astype(float);y=a[field].astype(float)
    e=a.get(field+'_ERR',np.ones_like(x)).astype(float)
    q=a['QUALITY'];valid=np.isfinite(x+y+e)&(y>0)&(e>0)
    return SimpleNamespace(t=x,y=y,e=e,qual=q,ok=valid&(q==0),valid=valid,
       dt=h['exposure_day'],fac=h['sap_factor'] if mode=='sap' else 1.,
       s=s,a=a,mode=mode,lo=np.nanmin(x),hi=np.nanmax(x))
# From src/hip_phot.py
def transit(tau,p,k,b,d,u=.36,v=.23,exp=1/720.,n=3):
    # Circular geometry parameterized by T14 in days, not assuming stellar density.
    phase=tau if n==1 else (tau[:,None]+np.linspace(-.5+.5/n,.5-.5/n,n)[None,:]*exp).ravel()
    c=((1.+k)**2-b*b)/(np.sin(np.pi*d/p)**2)
    z=np.sqrt(b*b+c*np.sin((np.pi*2./p)*phase)**2)
    f=batman._quadratic_ld._quadratic_ld(z,k,u,v,1)
    if n>1:f=f.reshape(-1,n).mean(axis=1)
    return (f-1.)*1.e6

# From src/hip_auxlikelihood.py
def robust(x):
    return np.nanmedian(abs(x-np.nanmedian(x)))*1.482602

def basis(t,degree=1):
    z=t-np.median(t)
    return np.column_stack([z**d for d in range(degree+1)])

def projector(t,X,scale,amp,rho):
    """Log normalization with flat coefficients and inverse-Cholesky residuals."""
    gp=GaussianProcess(terms.Matern32Term(sigma=amp,rho=rho))
    gp.compute(t-t.min(),yerr=scale)
    inv=1./np.sqrt(gp._d)
    def white(Y):
        Y=np.array(Y,order='C',dtype='f8',copy=True)
        driver.solve_lower(gp._t,gp._c,gp._U,gp._W,Y,Y)
        return Y*inv[:,None]
    Q,R=np.linalg.qr(white(X),mode='reduced')
    const=-np.log(np.abs(np.diag(R))).sum()-.5*np.log(gp._d).sum()
    def apply(Y,coef=False):
        A=white(Y)
        e=Q.T@A
        if coef:return solve_triangular(R,e)
        return A-Q@e
    return const,apply

def grid(red='reference'):
    # Equal grid weights in log amplitude and log correlation length. A 10 ppm
    # low end includes nearly white alternatives at this precision. Hours to days.
    if red=='small':
        return [(r,x/24.)for r in [15.,35.,80.,170.]for x in [.5,1.5,4.]]
    if red=='white':return [(1.e-4,1./24.)]
    if red=='broad':return [(r,x/24.)for r in [100.,200.,400.,800.,1600.,3200.,6400.]for x in [.5,1.5,4.5,13.5]]
    return [(r,x/24.) for r in [10.,25.,60.,150.,375.,930.,2330.,5800.] for x in [.5,1.5,4.5,13.5]]

# From src/multi_series.py
def block(t,x,fac=1.65):
    mask=np.zeros_like(x,dtype=bool)
    if fac<=0:return mask
    for r in signals(t).itertuples():
        if .3<r.pl_orbper<5000.:
            d=r.pl_trandur/24.
            if not .008<d<.55:d=.121
            mask|=abs(delta(x,r.pl_orbper,r.t0))<d*.5*fac
    return mask

def cycles(v,p,e,d):
    return np.arange(int(np.ceil((v.lo-e-.5*d)/p)),int(np.floor((v.hi-e+.5*d)/p))+1,dtype=int)

def vis(v,t,tc,d,cy,degree=1,width=3.,fac=1.65,policy='clean',binwin=1,maxspan=.99):
    span=min(maxspan,max(.25,d*width))
    x=v.t-tc
    ok=v.ok.copy()
    if policy=='extend':ok=v.valid&((v.qual&~(128|4096|32768|16384))==0)
    ok&=~block(t,v.t,fac)
    i=np.flatnonzero((abs(x)<span)&ok)
    if len(i)<11 or sum(abs(x[i])<.525*d)<max(1.9,.2*d/v.dt):return
    # Do not tie a trend across a long gap.
    i=min(np.split(i,np.flatnonzero(np.diff(v.t[i])>max(.16,d*.95))+1),key=lambda ii:np.min(abs(x[ii])))
    if len(i)<11:return
    xx=x[i];off=abs(xx)>.75*d
    if off.sum()<6 or sum(abs(xx)<.525*d)<max(1.9,.2*d/v.dt):return
    y=v.y[i];err=v.e[i]
    f0=np.median(y[off])
    y=(y/f0-1.)*1.e6/v.fac;err=(err/f0)*1.e6/v.fac
    groups=(np.diff(xx)<1.5*v.dt)&off[:-1]&off[1:]
    wn=robust(np.diff(y)[groups])/np.sqrt(2.)if groups.sum()>4 else robust(np.diff(y))/np.sqrt(2.)
    if not wn>0.:return
    ffac=wn/np.median(err)
    # Impute uncertainty for products lacking per-point errors.
    err*=ffac if not .02<ffac<50. else max(.8,ffac)
    # Exclude isolated spikes >8 local differences, never individual low cadences.
    bad=np.zeros(len(i),bool)
    bad[1:-1]=(y[1:-1]-np.maximum(y[:-2],y[2:]))>8*wn
    i=i[~bad];xx=xx[~bad];y=y[~bad];err=err[~bad]
    n0=len(i);exp=v.dt
    if binwin>1 and exp<.002:
        gb=np.floor((v.t[i]-v.t[i[0]])/v.dt/binwin+.0001).astype('i8')
        wt=err**-2.
        den=np.bincount(gb,weights=wt);q=np.bincount(gb)>=max(1,.70*binwin)
        avg=lambda v:np.bincount(gb,weights=v*wt)[q]/den[q]
        xx=avg(xx);y=avg(y);err=1./np.sqrt(den[q]);exp*=binwin
    if len(xx)<7 or not np.all(np.diff(xx)>0):return
    X=basis(xx,degree)
    return SimpleNamespace(tic=t,s=v.s,t=xx+tc,x=xx,y=y,err=err,dt=exp,d=d,degree=degree,X=X,n=len(xx),tc=tc,
              cy=int(cy),wn=wn,n0=n0,inside=sum(abs(xx)<.5*d),left=sum(xx<-.75*d),right=sum(xx>.75*d),width=width,fac=fac,
              flagcount=sum(v.qual[i]!=0),dt0=v.dt,mode=v.mode,ids=i,base=f0)

# From src/multi_residual.py
def template(q,dt,exp):
    ok=abs(dt)<.57*q.days+.5*exp
    g=np.zeros_like(dt)
    if ok.any():g[ok]=-transit(dt[ok],q.period,q.k,q.b,q.days,q.u,q.v,exp,n=min(51,max(3,int(exp*1440.)|1)))/q.depth
    return g

def getcurve(w,red='reference'):
    # Use just the quadratic coefficients, sum the mixtures over the joint depth.
    Y=np.column_stack([w.y,w.g])
    L=[]
    for amp,rho in grid(red):
        const,f=projector(w.x,w.X,w.err,amp,rho)
        r,h=f(Y).T
        L.append([const-.5*(r@r),-r@h,h@h])
    L=np.array(L);L[:,0]-=logsumexp(L[:,0]);return L

def joint(curves,dep):
    on=np.linspace(-dep*2.,dep*4.,1441)
    ll=sum(logsumexp(l[:,0,None]+l[:,1,None]*on[None,:]-.5*l[:,2,None]*on[None,:]**2,axis=0) for l in curves)
    w=softmax(ll)
    a,b,c=np.interp([.158655,.5,.841345],np.cumsum(w)-.5*w,on)
    return dict(n=len(curves),joint_dep=b,joint_se=.5*(c-a),z=b/(.5*(c-a)),atref=np.interp(dep,on,ll),best=ll.max())

# From src/tic425_fit.py
T=425561347

SECS=[27,67,92,94]

params=[(14.245071684587813,2044.15,2.30,1131.60,'trial'),(5.7772122377363,2040.86632,2.56341,1470.,'TOI-2215.01'),(2.216142,3803.2097,1.58,467.,'published-2.216')]

def masks(time,j,f=.82):
    v=np.zeros(len(time),bool)
    for l,(p,e,h,r,name)in enumerate(params):
        if l!=j:v|=abs(delta(time,p,e))<f*h/24.
    return v

# From src/tic425_pixels.py
def models():return [body(j)for j in range(3)]

def events(s):
    v=lc(T,s)
    for j,m in enumerate(models()):
        if s==13 and j:continue
        for i in cycles(v,m.period,m.epoch,m.days):
            mid=m.epoch+m.period*i
            if np.sum((abs(v.t-mid)<.5*m.days)&v.ok)>2:yield j,int(i),float(mid)

# From src/tic425_phot.py
def region(s,cy,source='pdc',how='sub',deg=1,width=3.,binwin=1,delta_h=0.,q=None):
    m=body(0)if q is None else q
    tc=m.epoch+cy*m.period+delta_h/24.;v=copy(lc(T,s,source))
    if how=='mask':v.ok=v.ok&~masks(v.t,0)
    w=vis(v,T,tc,m.days,cy,fac=0.,degree=deg,width=width,binwin=binwin)
    if w is None:return
    w.g=template(m,w.x,w.dt)
    w.raw=w.y.copy()
    extra=0;overlap=0.
    w.known=np.zeros_like(w.y)
    for b in models()[1:]:
        dt=delta(w.t,b.period,b.epoch)
        x=template(b,dt,w.dt)
        if sum(x>.01)<1:continue
        extra+=1
        loss=x*b.depth
        w.known+=loss
        overlap+=loss@w.g/(w.g@w.g)
        if how=='sub':w.y=w.y+loss
        if how=='free':w.X=np.column_stack([w.X,-x])
        if how=='robust':
            gx=np.gradient(x)
            w.X=np.column_stack([w.X,-x,gx])
    w.extra=extra;w.overlap=overlap
    if np.linalg.matrix_rank(w.X)<w.X.shape[1]:return
    return w

def allvis(source='pdc',how='sub',deg=1,width=3.,binwin=1):
    for s in [13]+SECS:
        for j,cy,mid in events(s):
            if j!=0:continue
            w=region(s,cy,source,how,deg,width,binwin)
            if w is not None:yield w

