"""One-event C19 recovery kernel. No network or catalog access."""
from types import SimpleNamespace as NS
import math
import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import logsumexp
from joint import shape,CAD,mad

NSTEP=512
NDRAW=256
DF=16.
NOMINAL=(3536.51806924,3543.77302294)
MASK_ALLOW=16|128|8192|262144


def scale(y):
    return max(1.e-12,float(mad(y)))


def prepare(d,kind,strict=False,injection=None,adjust=False):
    t=d['TIME'].astype(float);f=d[kind+'_FLUX'].astype(float);q=d['SAP_QUALITY'].astype(np.int64)
    selected=np.isfinite(t+f)&(f>0.)&((q==0)if strict else ((q&~MASK_ALLOW)==0))
    pos=kind=='SAP' or adjust
    if pos:
        a,b=(d[k].astype(float)for k in ('POS_CORR1','POS_CORR2'))
        selected&=np.isfinite(a+b)
    if selected.sum()<170:return
    f=(f/np.median(f[selected])-1.)*1.e6
    if injection is not None:f=f-injection
    n=len(t);idx=np.where(selected)[0]
    x=t[idx]-np.mean(t[idx])
    # Linear-spline time background. Position terms are optional on PDC data and mandatory on SAP.
    Z=[np.ones(len(x)),x]
    for k in np.arange(-3.,3.01,.60):Z.append(np.maximum(0.,x-k))
    if pos:
        p=np.column_stack([a[idx],b[idx]])
        p-=np.median(p,axis=0)
        p=p@np.linalg.svd(p,full_matrices=False)[2].T
        u,v=[np.clip(z/max(1.e-3,scale(z)),-5.,5.)for z in p.T]
        Z.extend([u,v,u*u,u**3,u*v,v*v,u*x])
    X=np.column_stack(Z);y=f[idx];keep=np.ones(len(y),bool)
    for j in range(3):
        coeff=np.linalg.lstsq(X[keep],y[keep],rcond=1.e-8)[0]
        residual=y-X@coeff
        limit=max(8000.,8.*scale(residual[keep]))
        alt=np.abs(residual)<limit
        if sum(alt)<160:return
        if np.array_equal(alt,keep):break
        keep=alt
    idx=idx[keep]
    Q,sv,_=np.linalg.svd(X[keep],full_matrices=False)
    Q=Q[:,sv>1.e-8*sv[0]]
    y=y[keep];y=y-Q@(Q.T@y)
    delta=np.diff(y)[np.diff(t[idx])<1.5*CAD]
    if len(delta)<90:return
    sig=max(10.,scale(y),scale(delta)/2.**.5)
    if kind=='PDCSAP':
        formal=np.nanmedian(d['PDCSAP_FLUX_ERR'][idx])/np.nanmedian(d['PDCSAP_FLUX'][idx])*1.e6
        if np.isfinite(formal):sig=max(sig,formal)
    # RED terms use only cadence runs, never bridge a removed sample.
    rates=[1.]
    for k in (3,6,9):
        z=np.convolve(y,np.ones(k)/np.sqrt(k),mode='valid')
        z=z[(t[idx[k-1:]]-t[idx[:1-k]])<(k-.5)*CAD]
        if len(z)>25:rates.append(scale(z)/sig)
    infl=max(rates)
    return NS(t=t[idx],y=y,Q=Q,sigma=sig*infl,white=sig,scale=infl,indices=idx,
              size=n,source=kind,strict=strict,removed=int(sum(~keep)))


def forecast(draws,e):
    assert draws.shape==(2048,5) and np.all(np.isfinite(draws))
    sel=draws[4::8].copy()
    n={246296954:24,245953583:18}[e]
    return np.column_stack([sel[:,0]+n*sel[:,1],sel[:,2:]])


def grid(samples,interval,steps):
    ref=np.median(samples[:,0]);lo,hi=interval
    assert lo<ref<hi
    d=np.arange(steps)*(hi-lo)/steps
    shift=np.where(d+ref<hi,d,d-(hi-lo))
    return shift


def sparse(t,samples,shift):
    c,d,r,p=samples.T
    centers=(shift[:,None]+c).ravel()
    dr=np.broadcast_to(d,(len(shift),len(d))).ravel()
    rr=np.broadcast_to(r,(len(shift),len(d))).ravel()
    lo=np.searchsorted(t,centers-(dr+CAD)*.5)
    hi=np.searchsorted(t,centers+(dr+CAD)*.5)
    n=hi-lo;ptr=np.r_[0,np.cumsum(n)]
    rows=np.repeat(np.arange(len(n)),n)
    idx=lo[rows]+np.arange(len(rows))-ptr[rows]
    vals=shape(t[idx]-centers[rows],dr[rows],rr[rows])
    H=csr_matrix((vals,idx,ptr),shape=(len(centers),len(t)))
    return H


def evaluate(s,samples,interval=NOMINAL,steps=NSTEP):
    shift=grid(samples,interval,steps)
    H=sparse(s.t,samples,shift)
    qty=len(samples)
    raw=H.multiply(H);u=np.asarray(raw.sum(axis=1)).ravel()
    proj=H@s.Q;info=np.maximum(0.,u-np.einsum('ij,ij->i',proj,proj))
    num=-(H@s.y);snr=num/(s.sigma*np.sqrt(np.maximum(1.e-20,info)))
    expect=np.tile(samples[:,3],steps)*np.sqrt(info)/s.sigma
    support=CAD*np.asarray(H.sum(axis=1)).ravel()/np.tile(samples[:,1]*(1.-samples[:,2]),steps)
    peak=raw.max(axis=1).toarray().ravel()/np.maximum(1.e-20,u)
    # No data means unit predictive likelihood under either sign.
    use=(support>=.50)&(peak<=.88)&(info>1.e-12)
    r=NS(offsets=shift,support=support[:qty],usable=use[:qty],expected=expect[:qty],peak=peak[:qty],
         amp=num[:qty]/np.maximum(info[:qty],1.e-20),z=snr[:qty])
    for sg,key in ((1,'dip'),(-1,'rise')):
        scores=.5*(DF+1.)*(np.log1p(snr**2/DF)-np.log1p((sg*snr-expect)**2/DF))
        L=np.where(use,scores,0.).reshape(steps,qty)
        val=logsumexp(L,axis=1)-np.log(qty)
        w=np.exp(L[0]-logsumexp(L[0]))
        setattr(r,key,NS(value=float(val[0]),curve=val,weight=w,
                rank=float(np.mean(val>=val[0])),z=float(w@(sg*snr[:qty]*use[:qty]))))
    return r


def summary(s,v):
    return dict(n=len(s.t),sigma=s.sigma,white=s.white,red=s.scale,clipped=s.removed,
            support=v.usable.mean(),sensitive=np.mean(v.usable&(v.expected>=1.30)),
            expected=np.median(v.expected),score=v.dip.value,rise=v.rise.value,
            phase_rank=v.dip.rank,brightness_rank=v.rise.rank,z=v.dip.z)


def deletion(s,sample):
    c,d,r,p=sample
    h=shape(s.t-c,d,r)
    g=h-s.Q@(s.Q.T@h)
    norm=g@g;num=-g@s.y
    if norm<1.e-10:return dict(core=0,z=0.,worst=0.,depth_ratio=0.,peak_share=1.)
    keep=np.flatnonzero(h>.1)
    if not len(keep):return dict(core=0,z=0.,worst=0.,depth_ratio=0.,peak_share=1.)
    leverage=1.-np.sum(s.Q[keep]**2,axis=1)
    a=np.maximum(1.e-12,norm-g[keep]**2/np.maximum(1.e-10,leverage))
    b=num+g[keep]*s.y[keep]/np.maximum(1.e-10,leverage)
    loss=b/(s.sigma*np.sqrt(a))
    return dict(core=len(keep),z=num/np.sqrt(norm)/s.sigma,worst=min(loss),depth_ratio=num/norm/p,
                peak_share=max(-g[keep]*s.y[keep])/max(1.e-10,num),mid=c,width=d)


def closest(s,v,samples):
    ok=np.where(v.usable,v.dip.weight,-1.)
    return deletion(s,samples[int(np.argmax(ok))])
