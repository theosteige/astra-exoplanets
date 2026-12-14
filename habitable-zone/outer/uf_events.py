"""Exposure-integrated event bank on public TGLC discovery visits."""
from uf_fetch import *
from scipy.special import ndtr
WIDTH=np.array([.69,.91,1.16,1.52,2.08])/24.
KEEP=18
RATIO=109.076

def mad(a,axis=None):
    return 1.4826022185*np.median(abs(a-np.median(a,axis=axis,keepdims=True)),axis=axis)

def prep(x,A):
    sector=int(x['sector'])
    t=A['time'];flu=np.column_stack((A['cal_aper_flux'],A['cal_psf_flux'])).astype(float)
    good=np.isfinite(t)&np.all(np.isfinite(flu),axis=1)&(A['TESS_flags']==0)&(A['TGLC_flags']==0)
    t=t[good];y=flu[good]
    if len(t)<300 or np.any(np.diff(t)<=0):return
    dt=np.median(np.diff(t));nom=(30. if sector<=26 else 10.)/1440.
    if abs(dt/nom-1.)>.03 or np.ptp(t)>32 or np.ptp(t)<8:return
    center=np.median(y,axis=0)
    if np.min(center)<=0:return
    y=y/center-1.
    white=mad(np.diff(y,axis=0)[np.diff(t)<1.5*dt],axis=0)/np.sqrt(2.)
    if np.any(white<=0)or not np.all(np.isfinite(white)):return
    return dict(t=t,y=y,sec=sector,dt=float(dt),noise=white)

def trap(u):
    return np.clip((.5-abs(u))/.13,0.,1.)

def integrated(u,dt):
    return sum(trap(u+k*dt)for k in np.linspace(-4./9.,4./9.,9))/9.

def event_matrix(v,c,h):
    t,y,dt=v['t'],v['y'],v['dt']
    # Equal cadence weights. Fit a line jointly with a negative trapezoid per center.
    n=int(np.ceil(2.45*h/dt))+2
    idx=np.searchsorted(t,c)[:,None]+np.arange(-n,n+1)
    jj=np.clip(idx,0,len(t)-1)
    u=(t[jj]-c[:,None])/h
    use=(jj==idx)&(abs(u)<=2.45)
    count=use.sum(axis=1)
    H=integrated(u,dt/h)*use
    good=(count>=7)&(H.max(axis=1)>.32)&(np.sum(H,axis=1)*dt/h>=.5)
    good&=(np.sum(use&(u<-.67),axis=1)>=2)&(np.sum(use&(u>.67),axis=1)>=2)
    n1=np.maximum(1,count)
    x=(u-np.sum(u*use,axis=1)[:,None]/n1[:,None])*use
    xx=np.maximum(1e-10,(x*x).sum(axis=1))
    # Orthogonal projection removes separate local means and slopes from both channels.
    proj=H-use*(H.sum(axis=1)/n1)[:,None]-x*((H*x).sum(axis=1)/xx)[:,None]
    hh=np.sum(proj*proj,axis=1)
    good&=hh>.14
    hh=np.maximum(hh,1e-10)
    profiles=[]
    for j in range(2):
        a=y[jj,j]*use
        depth=-np.sum(a*proj,axis=1)/hh
        r=a-use*(a.sum(axis=1)/n1)[:,None]-x*((a*x).sum(axis=1)/xx)[:,None]+proj*depth[:,None]
        sigma=np.sqrt((r*r).sum(axis=1)/np.maximum(count-3,1))
        err=np.maximum(v['noise'][j],sigma)/np.sqrt(hh)
        profiles.extend([np.where(good,depth,0.),np.where(good,err,np.inf)])
    return np.column_stack(profiles)

def bank(v,h):
    step=h/8.
    c=np.arange(v['t'][0],v['t'][-1]+.4*step,step)
    a=np.vstack([event_matrix(v,z,h)for z in np.array_split(c,int(np.ceil(len(c)/1400)))])
    ok=np.isfinite(a[:,1]);n=int(ok.sum())
    if n>150:
        for k in (0,2):
            factor=max(1.,mad(a[ok,k]/a[ok,k+1]))
            a[:,k+1]*=factor
    else:a[:]=np.array([0.,np.inf,0.,np.inf])
    # Zero valid weight in the sentinel row for missed or masked windows.
    return dict(t=c,start=float(c[0]),end=float(c[-1]),step=step,h=h,sec=v['sec'],ok=n,profile=np.vstack([a,[0.,np.inf,0.,np.inf]]))

def seeds(b,sign):
    a=b['profile'][:-1]
    z=sign*a[:,0]/a[:,1]
    eligible=(z>=1.25)&(sign*a[:,2]/a[:,3]>=-1.)
    order=np.argsort(-z,kind='stable')
    inds=[]
    for j in order:
        if not eligible[j]:continue
        if any(abs(j-i)<9 for i in inds):continue
        inds.append(j)
        if len(inds)==KEEP:break
    return b['t'][inds]

def periodic(B,P,C):
    # At most one sampled template per predicted event and detector visit.
    P=np.atleast_1d(P);C=np.atleast_1d(C)
    d=[];cycles=[];sectors=[]
    for b in B:
        nmax=int(np.ceil((b['end']-b['start'])/min(P)))+1
        ks=np.ceil((b['start']-C)/P)[:,None].astype(int)+np.arange(nmax)[None,:]
        u=(C[:,None]+ks*P[:,None]-b['start'])/b['step']
        idx=np.rint(u).astype(int)
        idx[(idx<0)|(idx>=len(b['t']))]=-1
        d.append(b['profile'][idx]);cycles.append(ks);sectors.extend([b['sec']]*nmax)
    return np.concatenate(d,axis=1),np.concatenate(cycles,axis=1),np.array(sectors)
