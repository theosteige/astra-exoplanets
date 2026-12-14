"""Independent local, within-pointing-segment shape estimator for K2 C18."""
from types import SimpleNamespace as NS
import numpy as np
from scipy.special import logsumexp
from scipy.stats import t as student
from fill_return_score import DEPTH,PRIOR,AMPLITUDE,GRID,CAD,DSTEP,template,clock,mad

WIDTH=7
OFF=np.arange(-WIDTH,WIDTH+1)
N=2*WIDTH+1
CHANNELS=('sap','sf','pdc')


def nearest(t,centers):
    valid=np.flatnonzero(np.isfinite(t))
    j=np.searchsorted(t[valid],centers)
    l=valid[np.maximum(0,j-1)];r=valid[np.minimum(j,len(valid)-1)]
    return np.where(abs(t[l]-centers)<abs(t[r]-centers),l,r)


def accepted(a):
    i=np.arange(WIDTH,len(a.t)-WIDTH)
    j=i[:,None]+OFF
    t=a.t[j];pos=a.xy[j]
    valid=np.all((a.flag[j]==0)&np.isfinite(t)&np.isfinite(pos).all(axis=2),axis=1)
    for key in ('sap','sf'):
        f=getattr(a,key)[j]
        valid&=np.all(np.isfinite(f)&(f>0.),axis=1)
    ok=valid&np.all(abs(np.diff(t,axis=1)-CAD)<.015*CAD,axis=1)
    delta=np.diff(pos,axis=1)
    step=np.sqrt((delta**2).sum(axis=2))
    ok&=np.max(step,axis=1)<.105
    ok&=np.max(step,axis=1)<np.maximum(.028,4.*np.median(step,axis=1))
    selection=np.zeros(len(a.t),dtype=bool)
    selection[i]=ok
    return selection


def hfun(dt,duration):
    if duration is None:return template(dt)
    y=np.zeros_like(dt)
    for dd in (np.arange(13)-6)/13.:
        y+=np.clip((.5*duration-abs(dt+CAD*dd))/(.12*duration),0.,1.)/13.
    return y


def orthogonal(y,x):
    # Short fixed windows. Discard the nuisance subspace itself. This
    # approach never predicts through a reset or from another flight path.
    return y-(x*((y[:,:,None]*x).sum(axis=1))[:,None,:]).sum(axis=2)


def layout(a,duration=None):
    valid=accepted(a)
    i=nearest(a.t,GRID)
    ix=np.flatnonzero(valid[i]&(abs(a.t[i]-GRID)<.51*CAD))
    if len(ix)<380:return
    index=i[ix,None]+OFF
    dt=a.t[index]-GRID[ix,None]
    h=hfun(dt,duration)
    x=(dt-dt[:,WIDTH,None])/(WIDTH*CAD)
    u,v=a.xy[index].transpose(2,0,1)
    slow=np.stack([np.ones_like(x),x,x*x],axis=2)
    point=np.concatenate([slow,(u-u.mean(axis=1,keepdims=True))[:,:,None],(v-v.mean(axis=1,keepdims=True))[:,:,None]],axis=2)
    s=np.linalg.qr(slow,mode='reduced').Q
    r,upper=np.linalg.qr(point,mode='reduced')
    active=np.min(abs(np.diagonal(upper,axis1=1,axis2=2)),axis=1)>1.e-8
    # Require residualized transit-template energy in both fits.
    arms={}
    for key,F in [('sap',r),('sf',s),('pdc',s)]:
        v=orthogonal(h,F)
        energy=(v*v).sum(axis=1)
        active&=energy>=.40
        arms[key]=(F,v,energy)
    ix=ix[active];index=index[active]
    if len(ix)<380:return
    arms={k:tuple(t[active]for t in values)for k,values in arms.items()}
    centers=i[ix]
    return NS(ix=ix,index=index,arms=arms,dt=dt[active],shape=h[active],mid=centers,
       valid_cadences=valid.sum(),mass=clock()[ix].sum(),duration=duration)


def value(a,L,k):
    x,v,energy=L.arms[k]
    y=getattr(a,k)[L.index]
    mask=np.isfinite(y).all(axis=1)&(y>0.).all(axis=1)
    y=np.where(mask[:,None],y,1.)
    r=orthogonal(1.e6*(y/np.median(y,axis=1)[:,None]-1.),x)
    amplitude=-(r*v).sum(axis=1)/energy
    remain=r+amplitude[:,None]*v
    # Robust calibration on all eligible windows in this reduction.
    # A high residual after the fit inflates local uncertainty.
    z=amplitude*np.sqrt(energy)
    sigma=max(12.,mad(z[mask]))if mask.sum()>120 else np.inf
    local=np.sqrt((remain**2).sum(axis=1)/(N-x.shape[2]-1))
    noise=np.maximum(sigma,.82*local)
    sd=noise/np.sqrt(energy)
    score=np.where(mask,amplitude/sd,0.)
    impulse=np.max(abs(v*r),axis=1)/np.maximum(.1,abs(amplitude)*energy)
    return NS(y=-r,d=amplitude,sd=sd,z=score,sigma=sigma,local=local,share=impulse,noise=noise,
              mask=mask&np.isfinite(sd))


def measure(a,L):
    s={k:value(a,L,k)for k in CHANNELS}
    u,v=s['sap'],s['sf']
    # Equal-weight signed z. Normalize conservatively for the same pixels.
    sd=2./(1./u.sd+1./v.sd)
    z=.5*(u.z+v.z)
    return NS(d=z*sd,sd=sd,z=z,s=s)


def alternate(dt,H,q,direction):
    # Project analytic integrated fast/slow exponential alternatives onto
    # precisely the same sampled nuisance space as the transit.
    t=dt/CAD
    start=np.arange(-3.5,3.51,.25)
    shapes=[]
    for sign in (-1.,1.):
        x=sign*(t[None,:]-start[:,None])
        for tail in (.5,1.,1.75,2.75,4.,6.):
            for frac in (.08,.25):
                rise=tail*frac
                def integral(a):return rise*np.exp(np.minimum(0.,a)/rise)+tail*(1.-np.exp(-np.maximum(0.,a)/tail))
                shapes.append(integral(x+.5)-integral(x-.5))
    a=np.vstack(shapes)
    b=np.vstack([template((dt[None,:]-CAD*np.arange(-.5,.51,.25)[:,None])/s)for s in (.88,1.,1.12)])
    def gain(g):
        g=g-(g@H)@H.T
        z=(direction*g)@q/np.sqrt(np.maximum(1.e-8,np.sum(g*g,axis=1)))
        return .5*max(0.,z.max())**2
    return gain(b)-gain(a)


def signed(m,L,sg):
    w=clock()[L.ix]
    z=m.z*sg
    ratio=sg*m.d/DEPTH
    expected=DEPTH*AMPLITUDE/m.sd[:,None]
    ll=12.5*(np.log1p(z[:,None]**2/24.)-np.log1p((z[:,None]-expected)**2/24.))
    val=logsumexp(ll+np.log(PRIOR),axis=1)
    joint=val+np.log(w)
    integrated=np.logaddexp(np.log1p(-w.sum()),logsumexp(joint))
    # Mean of two dependent z-scores can only exceed c if at least one
    # reaches c. Retain the 2x union factor and every grid point.
    family=np.minimum(1.,2.*len(GRID)*student.sf(z,24))
    support=(z>=3.)&(ratio>=.5)&(ratio<=1.6)
    for k in ('sap','sf'):
        u=m.s[k]
        support&=u.mask&(sg*u.z>=2.5)&(sg*u.d>.24*DEPTH)&(sg*u.d<1.98*DEPTH)&(u.share<.65)
    a=m.s['sap'];b=m.s['sf'];p=m.s['pdc']
    support&=abs(a.d-b.d)<2.5*np.hypot(a.sd,b.sd)
    support&=(~p.mask)|(sg*p.z>=-1.)
    # One morphology evaluation only, with no shift to the runner-up.
    i=np.argmax(np.where(support,joint,-np.inf))if support.any()else np.argmax(joint)
    delta={}
    for k in ('sap','sf'):
        u=m.s[k]
        delta[k]=alternate(L.dt[i],L.arms[k][0][i],u.y[i]/u.noise[i],sg)
    pulse=.5*(delta['sap']+delta['sf'])
    shaped=bool(support[i]and pulse>=np.log(3.)and min(delta.values())> -1.)
    stat=float(min(integrated,joint[i]+1.5))if shaped else -1000.
    qualified=bool(L.mass>=.08 and L.valid_cadences>=100)
    passes=bool(qualified and shaped and family[i]<.005 and integrated>=3. and joint[i]>=2.3)
    q=dict(sign=sg,qualified=qualified,verdict='eligible'if qualified else'insufficient',
       actual=GRID[L.ix[i]],index=L.ix[i],cadences=L.valid_cadences,covered_grid=len(w),covered_mass=w.sum(),
       signed_peak=z.max(),score=z[i],amp=sg*m.d[i],err=m.sd[i],maximum=joint.max(),log_evidence=integrated,
       individual=joint[i],trial_ref=family[i],fit_eligible=bool(support[i]),contrast=pulse,sap_contrast=delta['sap'],
       sf_contrast=delta['sf'],shape=shaped,stat=stat,local=passes)
    for k,u in m.s.items():
        for col in ('z','d','sd','share','mask'):
            v=getattr(u,col)[i]
            q[k+'_'+col]=float(v)if np.isfinite(v)else None
        q[k+'_scale']=u.sigma if np.isfinite(u.sigma)else None
    return q,NS(grid=L.ix,joint=joint,score=z,family=family,eligible=support)


def judge(a,L):
    if L is None:
        return {sg:(dict(qualified=False,verdict='no_windows',sign=sg,stat=-1000.,local=False),None)
                         for sg in (1,-1)},None
    m=measure(a,L)
    return {sg:signed(m,L,sg)for sg in (1,-1)},m


def inject(a,epoch,sign):
    factor=1.-sign*DEPTH*1.e-6*template(a.t-epoch)
    d=vars(a).copy()
    for k in CHANNELS:d[k]=d[k]*factor
    return NS(**d)


def compare(first,opposite,ref):
    rank=(1.+np.sum(np.asarray(ref)>=first['stat']))/(len(ref)+1.)
    passing=bool(first['local']and not opposite['local']and len(ref)>=50 and rank<=.02)
    return dict(p=rank,n_ref=len(ref),pass_all=passing)
