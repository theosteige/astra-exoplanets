"""Joint CHEOPS nuisance + transit fit. Times BTJD, durations in days unless labeled hours, amplitudes in ppm.
The profile score is a matched-filter statistic. Its null is empirical, not unit Gaussian.
"""
from types import SimpleNamespace as Row
import numpy as np,math
from scipy.linalg import cho_factor,cho_solve
from ch_series import bin_visit,star,refs
def geometry(x,mid,dur):
    t=x.t
    def b(q):return np.searchsorted(t,mid+q*dur)
    lo=b(-.5);hi=b(.5);w=np.r_[0.,np.cumsum(x.N)]*x.cad
    coverage=np.minimum(1.,(w[hi]-w[lo])/dur)
    left=(w[b(-.54)]-w[b(-1.75)])/dur
    right=(w[b(1.75)]-w[b(.54)])/dur
    wing=np.minimum(left,right)
    # Require independent baseline before and after a transit at this duration.
    valid=(hi-lo>=4)&(coverage>=.23)&(wing>=.085)&(left+right>=.38)
    # Three nested boxes approximate a limb-darkened transit including short ramps.
    I=np.array([b(q)for q in (-.5,-.4375,-.365,.365,.4375,.5)])
    return Row(valid=valid,cover=coverage,left=left,right=right,wing=wing,I=I)
def profile(x,g,simple=False):
    """Maximize a restricted Gaussian likelihood over a fixed covariance grid.
    Integrate CHEOPS roll, background, centroid and contamination terms via their Gaussian priors.
    """
    y=x.y;t=x.t;n=len(t);idx=g.I[:,g.valid]
    if not idx.shape[1]:return
    # The intercept and local slope are free. Longer visits may carry an extra slow quadratic.
    u=(t-np.mean(t))/np.ptp(t)
    D=np.column_stack([np.ones(n),u]+([u*u]if np.ptp(t)>.72 else []))
    S=x.tr[:,:6]if simple else x.tr
    base=np.diag(x.e**2)
    if S.shape[1]:
        scales=np.where(np.arange(S.shape[1])<6,450.,240.)
        A=S*scales
        base+=A@A.T
    # Preserve real duration-scale structure by fitting it simultaneously with the noise.
    dy=np.sqrt(3.)*24.*abs(t[:,None]-t[None,:])
    opt=np.array([35.,100.,310.,900.,2700.,8500.,26000.])
    kernels=[(0.,None,1.)]
    for tau in [1.,6.]:
        z=dy/tau;k=(1.+z)*np.exp(-z)
        for a in opt:
            kernels.append((a,k,tau))
    eye=np.eye(n);l0=-np.inf;prof=np.full((2,idx.shape[1]),-np.inf)
    depth=np.zeros_like(prof);sd=np.zeros_like(prof);red=np.zeros_like(prof);time=np.zeros_like(prof)
    for a,K,tau in kernels:
        L=cho_factor(base+a*a*K if a else base,check_finite=False)
        V=cho_solve(L,eye,check_finite=False);R=V@D;H=D.T@R
        W=V-R@np.linalg.solve(H,R.T)
        wy=W@y
        log0=-.5*(float(y@wy)+2*np.log(np.diag(L[0])).sum()+np.linalg.slogdet(H)[1])
        l0=max(l0,log0)
        wd=np.zeros((n+1,n+1));wd[1:,1:]=np.cumsum(np.cumsum(W,axis=0),axis=1)
        py=np.r_[0.,np.cumsum(wy)]
        b=(py[idx[:3]].sum(axis=0)-py[idx[3:]].sum(axis=0))/3.
        c=np.zeros_like(b)
        for i,j in zip(idx[:3],idx[3:][::-1]):
            for k,l in zip(idx[:3],idx[3:][::-1]):
                c+=wd[j,l]-wd[i,l]-wd[j,k]+wd[i,k]
        c=np.maximum(c/9.,1.e-15)
        # Both signs use the very same regressors, hyperparameters and cuts.
        for j,sign in enumerate([1,-1]):
            fit=np.maximum(0.,b*sign/c);l=log0+.5*fit*b*sign
            q=l>prof[j];prof[j,q]=l[q];depth[j,q]=fit[q];sd[j,q]=1/np.sqrt(c[q]);red[j,q]=a;time[j,q]=tau
    z=np.sqrt(np.maximum(0.,2.*(prof-l0)))
    return Row(z=z,depth=depth,sd=sd,red=red,tau=time,idx=np.where(g.valid)[0])
def evaluate(x,mid,dur,simple=False):
    g=geometry(x,mid,dur)
    r=profile(x,g,simple)
    out=[]
    if r is None:return out
    for k,j in enumerate(r.idx):
        i=int(r.z[1,k]>r.z[0,k])
        out.append(dict(index=int(j),mid=float(mid[j]),hours=float(dur[j]*24.),z=float(r.z[i,k]),sign=1-2*i,depth=float(r.depth[i,k]),sd=float(r.sd[i,k]),red=float(r.red[i,k]),tau=float(r.tau[i,k]),cover=float(g.cover[j]),wing=float(g.wing[j]),left=float(g.left[j]),right=float(g.right[j])))
    return out
def domain(q,d):
    return max(5.,.96*q.p_in,(d/(q.tau*1.38))**3),min(310.,1.04*q.p_out,(d/(q.tau*.40))**3)
def grid(x,tic):
    q=star(tic);mids=[];dur=[]
    for h in [1.,1.3,1.65,2.05,2.55,3.15,3.90,4.85,6.,7.45,9.25,11.5,14.25]:
        d=h/24.;lo,hi=domain(q,d)
        if hi<=lo or np.ptp(x.t)<1.14*d:continue
        m=np.arange(x.t[0]+.52*d,x.t[-1]-.52*d,max(x.binning*.6,.036*d))
        mids.extend(m);dur.extend([d]*len(m))
    return np.asarray(mids),np.asarray(dur)
def search(x,tic,threshold=2.5):
    if x is None:return []
    m,d=grid(x,tic)
    if len(m)==0:return []
    out=evaluate(x,m,d)
    cand=[]
    for r in sorted(out,key=lambda r:-r['z']):
        if r['z']<threshold:break
        if any(y['sign']==r['sign']and abs(y['mid']-r['mid'])*24.<.44*max(y['hours'],r['hours']) for y in cand):continue
        cand.append(r)
    return cand
def controls(a,tic):
    fits=[]
    if a is None:return fits
    for p in refs()[0][tic]:
        epoch=math.ceil((a.t[0]-p.e)/p.p)
        mids=np.arange(p.e+p.p*epoch,a.t[-1],p.p);d=p.width/24.
        if not len(mids):continue
        x=bin_visit(a,tic,p.p)
        if x is None:continue
        for v in evaluate(x,mids,np.full(len(mids),d)):
            v.update(name=p.name,p=p.p,expected_depth=p.depth if np.isfinite(p.depth)else 0.)
            fits.append(v)
    return fits
