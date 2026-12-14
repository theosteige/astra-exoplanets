"""Predictive test of late visits and control stamps. No fitting of event times.

The optimal linear statistic for the forecast uses the D-averaged template
on each exposed cadence. For the likelihood comparison we integrate the
entire clock with correlations across events intact. Conditional on a data
mask, uniform phase controls use the identical template and affine fit.
"""
from dataclasses import dataclass
import numpy as np,pandas as pd
from scipy.special import logsumexp
from scipy.stats import chi2
from mixed_review import shape
from frontier_pixels import get_controls,dev
from frontier_scenes import HERE,C,write
import sys,math,time
NNULL=2048
NSTRICT=65536
def signal(samples,j,t,dt):
    tc=samples[:,0]+samples[:,1]*j
    d=samples[:,2]/24.
    return shape((t[None,:]-tc[:,None])/d[:,None],dt/d[:,None],samples[:,3,None])*samples[:,4,None]
class Event:
    def __init__(self,d,j,dt):
        c=d[:,0]+d[:,1]*j
        self.middle=np.median(c)
        self.j=j
        self.dt=dt
        self.dur=np.median(d[:,2])/24.
        spread=np.quantile(abs(c-self.middle)+d[:,2]/48.,.999)
        self.guard=max(spread+dt,.69*self.dur)
        self.half=self.guard+2.05*self.dur
        self.sigma=np.diff(np.quantile(c,[.16,.84]))[0]*12.
        n=math.ceil(self.guard*4320.)
        self.grid=np.arange(-n,n+1)/4320.
        self.model=np.concatenate([signal(d,j,g+self.middle,dt).mean(axis=0) for g in np.array_split(self.grid,len(self.grid)//384+1)])
        self.fish=self.model@self.model/4320./dt
        assert self.fish>0.
@dataclass
class Fit:
    n: np.ndarray
    u: np.ndarray
    w: np.ndarray
    q: np.ndarray
    top: np.ndarray
    topw: np.ndarray
    count: np.ndarray
    maxfrac: np.ndarray
    def z(self):
        return np.divide(self.u,np.sqrt(np.maximum(1.e-16,self.w)))
    def drop(self):
        return (self.u-self.top)/np.sqrt(np.maximum(1.e-16,self.w-self.topw))
def zeros(m):
    return Fit(*(np.zeros(m)for _ in range(8)))
def parts(d,t0,p,sets):
    store={}
    for sec,r in sets.items():
        tt=r['t'];ex=r['exp'][0]
        j0,j1=map(int,np.rint(([tt[0],tt[-1]]-np.array(t0))/p))
        for j in range(j0-1,j1+2):
            center=np.median(d[:,0]+d[:,1]*j)
            if center<tt[0]-.5*p-1. or center>tt[-1]+.5*p+1.:continue
            k=(j,ex)
            if k not in store:store[k]=Event(d,j,ex)
            v=store[k]
            assert v.half<.43*p
            yield sec,v,r
def affine(x,y,m,vis):
    # x and m include zeros where the support is missing.
    n=vis.sum(axis=1);s=x.sum(axis=1);r=(x*x).sum(axis=1)
    den=r*n-s*s
    assert np.min(den)>0.
    a=m.sum(axis=1);b=(m*x).sum(axis=1)
    q=m-((r*a-s*b)/den)[:,None]*vis-((n*b-s*a)/den)[:,None]*x
    return q
def partial(v,r,delta,channel,alternate=False,draws=None):
    # One chronological sector. No flux dependence in the mask or template.
    t=r['t']; y=(1.-r[channel])*1.e6;dt=v.dt
    e=np.diff(t)<1.55*dt
    noise=max(10.,dev(np.diff(y)[e])/np.sqrt(2.))
    R=v.half;h=v.guard;c=v.middle+delta
    k=np.flatnonzero((c>=t[0]-.45*h)&(c<=t[-1]+.45*h))
    if not len(k):return
    # Consecutive native exposure times, allowing small barycentric drift.
    width=int(math.ceil(2.01*R/dt))+4
    for at in range(0,len(k),max(32,200000//width)):
        i=k[at:at+max(32,200000//width)]
        a=np.searchsorted(t,c[i]-R);b=np.searchsorted(t,c[i]+R)
        assert np.max(b-a)<=width
        idx=a[:,None]+np.arange(width)
        ok=idx<b[:,None]
        idx=np.minimum(idx,len(t)-1)
        x=np.where(ok,t[idx]-c[i,None],0.)
        good=(np.sum(x< -h,axis=1)>=4)&(np.sum(x>h,axis=1)>=4)
        if not good.any():continue
        i=i[good];x=x[good];ok=ok[good];idx=idx[good]
        model=np.interp(x,v.grid,v.model,left=0.,right=0.)*ok
        coverage=(model*model).sum(axis=1)/v.fish
        valid=coverage>=.53
        if not valid.any():continue
        i=i[valid];x=x[valid];ok=ok[valid];idx=idx[valid];model=model[valid]
        d=ok*y[idx]
        q=affine(x,d,model,ok)
        if alternate:
            quad=affine(x,d,x*x,ok)
            q-=quad*((quad*q).sum(axis=1)/(quad*quad).sum(axis=1))[:,None]
        u=(q*d).sum(axis=1)/noise**2;w=(q*q).sum(axis=1)/noise**2
        assert min(w)>0 and np.isfinite(u+w).all()
        if draws is None:
            yield i,u,w
        else:
            assert len(i)==1 and i[0]==0 and delta[0]==0
            x0=x[0][ok[0]];yy=d[0][ok[0]];X=np.vander(x0,3 if alternate else 2)
            Q=np.linalg.qr(X,mode='reduced')[0]
            sam=signal(draws,v.j,x0+v.middle,dt)
            sam-=(sam@Q)@Q.T
            a0=sam@yy/noise**2;b0=(sam*sam).sum(axis=1)/noise**2
            yield i,u,w,coverage[valid][0],noise,a0,b0
def accumulate(segments,ds,channel='prf',alt=False):
    # The same orbital cycle can cross a sector boundary. Its contributions
    # must be added before counting events or doing a leave-event-out check.
    z=zeros(len(ds));pieces={}
    for s,v,r in segments:
        for i,u,w in partial(v,r,ds,channel,alt):
            if v.j not in pieces:pieces[v.j]=(np.zeros(len(ds)),np.zeros(len(ds)))
            a,b=pieces[v.j];a[i]+=u;b[i]+=w
    for j,(u,w)in pieces.items():
        z.n+=w>0;z.u+=u;z.w+=w
        z.q+=u*u/np.maximum(w,1.e-16)
        hit=(w>0)&((u>z.top)|(z.n==1))
        z.top[hit]=u[hit];z.topw[hit]=w[hit]
        z.count+=u>0
        z.maxfrac=np.maximum(z.maxfrac,w)
    z.maxfrac/=np.maximum(1.e-16,z.w)
    return z
def calibrated(z):
    a=z.z()
    ix=(z.n>=max(2,z.n[0]-1))&(z.w>.45*z.w[0])&(z.w<2.2*z.w[0]);ix[0]=False
    null=a[ix]
    sig=max(1.,dev(null))if len(null)>30 else 1.
    return sig,ix
def summary(z):
    sig,ix=calibrated(z);a=z.z()
    null=a[ix];n=len(null)
    p=(1.+np.sum(null>=a[0]))/(n+1.)
    anti=(1.+np.sum(null<=-a[0]))/(n+1.)
    ex=np.sqrt(z.w[0])
    # Null plus the deterministic expression for a mean signal, either sign.
    exp=np.sqrt(z.w[ix]);pos=null+exp;neg=-null+exp
    quant=lambda x:float(x) if np.isfinite(x)else None
    return dict(events=int(z.n[0]),positive=int(z.count[0]),frac=z.maxfrac[0],
      amplitude=a[0]/ex if ex>0 else None,amplitude_err=sig/ex if ex>0 else None,z=a[0],
      expected=ex/sig,scale=sig,z_cal=a[0]/sig,drop=z.drop()[0]/sig if z.n[0]>1 else None,
      qnull=n,p=p,p_anti=anti,med=np.median(null)if n else None,
      consistency=chi2.sf(max(0.,z.q[0]-a[0]**2)/sig**2,z.n[0]-1)if z.n[0]>1 else None,
      simple_lnL=(z.u[0]-.5*z.w[0])/sig**2,
      positive_inj=np.mean(pos>=5*sig)if n else None,negative_inj=np.mean(neg>=5*sig)if n else None)
def likelihood(segments,d,sig,channel,alternate,detail):
    a=np.zeros(len(d));b=np.zeros(len(d));rows=[]
    for s,v,r in segments:
        for i,u,w,cov,noise,at,bt in partial(v,r,np.array([0.]),channel,alternate,d):
            a+=at;b+=bt
            if detail:
                rows.append(dict(sector=s,cycle=v.j,epoch=v.middle,sigma_h=v.sigma,coverage=cov,
                    amp=u[0]/w[0],err=sig/np.sqrt(w[0]),z=u[0]/(np.sqrt(w[0])*sig),noise_ppm=noise))
    ll=lambda sign:logsumexp((sign*a-.5*b)/sig**2)-np.log(len(d))
    return dict(log_pred=ll(1.),log_inverse=ll(-1.)),rows
def test(d,sets,n=NNULL,channels=None):
    if channels is None:channels=[('prf',False),('small',False),('static',False),('prf',True)]
    t0,p,h,_,dep=np.median(d,axis=0)
    assert (np.sign(d[:,4])==np.sign(dep)).all()
    sub=d[len(d)//512//2::max(1,len(d)//512)]
    allseg=list(parts(sub,t0,p,sets))
    if not allseg:return {},[]
    exclude=max(2.4*h/24.,max(v.guard for _,v,_ in allseg)*2.1)
    assert exclude<.45*p
    ans={};details=[]
    for channel,alt in channels:
        tag='quadratic'if alt else channel
        size=n
        while True:
            # Random phase controls shared by the apertures, actual phase first.
            offset=np.random.default_rng(81423541).uniform(exclude,p-exclude,size)
            offset=np.r_[0.,np.where(offset>.5*p,offset-p,offset)]
            z=accumulate(allseg,offset,channel,alt)
            u=summary(z)
            if size<NSTRICT and tag=='prf' and u['z_cal']>3.9 and u['events']>=2:
                size=NSTRICT;continue
            break
        u['shifts']=size
        lg,rows=likelihood(allseg,d,u['scale'],channel,alt,tag=='prf')
        if tag=='prf':details=rows
        ans[tag]={**u,**lg}
    return ans,details
def bench():
    ans=[]
    for r,data in get_controls():
        d=np.array([[r['btjd'],r['period'],r['duration_hours'],.16,r['depth_ppm']]])
        a,details=test(d,data)
        v=a['prf'];print(r['label'],v['events'],round(v['z_cal'],3),round(v['expected'],3),v['p'],v['qnull'],round(v['log_pred'],2),round(a['small']['z_cal'],3),flush=True)
        ans.append(dict(label=r['label'],inputs=d[0].tolist(),scores=a,events=details))
    write(C/'control_scores.json',ans)
if __name__=='__main__'and sys.argv[1:]==['controls']:bench()
