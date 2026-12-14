"""Signed FCOR transit-versus-flare diagnostic at one already selected peak."""
import numpy as np
from fill_return_score import CAD,DEPTH,template,curve,mad

MINIMUM=np.log(3.)


def alternative(a,tc,sg=1,duration=.11014):
    use=a.keep & np.isfinite(a.fc)&(a.fc>0.)&(abs(a.t-tc)<.34)
    t=(a.t[use]-tc)/CAD
    if len(t)<15 or min((t<-5.).sum(),(t>5.).sum())<4:return
    y=-sg*1.e6*(a.fc[use]/np.median(a.fc[use])-1.)
    dt=CAD*t
    wings=abs(dt)>.11
    X=np.column_stack((np.ones_like(t),t/15.))
    W=np.eye(len(t))-X@np.linalg.solve(X.T@X,X.T)
    line=X@np.linalg.lstsq(X[wings],y[wings],rcond=1.e-11)[0]
    noise=max(20.,mad((y-line)[wings]))
    noise=max(noise,mad(np.diff(y)[wings[:-1]&wings[1:]&(np.diff(t)<1.5)])/np.sqrt(2.))
    if not np.isfinite(noise):return
    def pscore(h):
        # Shared Gaussian scatter, common offset/slope, one nonnegative
        # amplitude under each model. Additional templates favor flares.
        v=h@W
        z=np.maximum(0.,v@y)/(noise*np.sqrt(np.maximum(1.e-9,np.sum(v*v,axis=1))))
        return .5*np.max(z)**2
    shift=np.arange(-1.,1.01,.25)
    trans=template((dt[None,:]-CAD*shift[:,None])*.11014/duration)
    a0=pscore(trans)
    start=np.arange(-3.5,3.51,.25)
    rows=[]
    for direction in (1.,-1.):
        # Average the two-sided exponential analytically over an exposure.
        t1=direction*(t[None,:]-start[:,None])
        for tail in (.5,1.,1.75,2.75,4.,6.):
            for fraction in (.08,.25):
                rise=tail*fraction
                def integral(x):
                    return rise*np.exp(np.minimum(0.,x)/rise)+tail*(1.-np.exp(-np.maximum(0.,x)/tail))
                rows.append(integral(t1+.5)-integral(t1-.5))
    flare=np.vstack(rows)
    a1=pscore(flare)
    return dict(delta=a0-a1,trans=a0,flare=a1,local_noise=noise,n_shape=len(t))


def refine(a,r):
    # A shape veto can remove the sole previously selected peak. No
    # reselection, alternate depth or other opportunity is introduced.
    if r['status']!='ok':return dict(metric=-1000.,accepted_shape=False,shape_ok=False)
    v=alternative(a,r['epoch'],r['sign']) if not r.get('veto',True)else None
    ok=v is not None and v['delta']>=MINIMUM
    return dict(metric=r['stat']if ok else -1000.,accepted_shape=bool(ok and r['pass_local']),
                shape_ok=bool(ok),**(v or {}))
