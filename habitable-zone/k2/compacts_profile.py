"""Fixed-clock shape and detector-status challenges. Change sign only, never recenter."""
from types import SimpleNamespace as NS
import numpy as np
from scipy.special import logsumexp
from anchored_model import centers,kernel,bf,projection
from deep_kernel import build,CAD
from deep_diagnostics import protect,summary,events

def stack(u,q):
    if u is None or len(u.t)<500 or np.ptp(u.t)<.5*q['period']:return None
    return build(u,protect=protect(u.t,q))
def statistic(s,q):
    if s is None:return summary([])
    return summary(events({s.c:s},q))
def morph(s,v,flagged):
    if s is None:return dict(shape_n=0,shape_pass=False),[]
    y=s.y;t=s.t;sign=v['sign'];d=v['duration']
    cohort=[];wings=[];info=[]
    for cycle,tc in centers(t,v['period'],v['epoch']):
        matched=kernel(t,tc,d)
        if matched is None:continue
        ids,x,H,cover=matched
        gap=min(abs(flagged-tc),default=1000.)
        stable=bool(gap>.5*(d+CAD))
        # Profile a local quadratic, account for measured lag-1 covariance.
        rho=max(s.rho,0.)
        K=projection(x,s.sig,rho)
        dep=H.T@K@(-sign*y[ids]);P=np.maximum(0.,np.einsum('ij,ij->j',H,K@H))
        if P[0]<1.e-16:continue
        j=np.argmin(abs(x));b=np.arange(len(x))!=j
        J=projection(x[b],s.sig,rho)
        h=H[b,0]
        wa=max(0.,h@J@h);wb=h@J@(-sign*y[ids][b])
        z=dep[0]/P[0]**.5
        info.append(dict(cycle=cycle,center=tc,z=z,kept=stable,gap_flag=gap,coverage=cover,
             depth=dep[0]/P[0],error=P[0]**-.5,wing=wb/np.sqrt(max(wa,1.e-20))))
        if stable:
            cohort.append(np.stack([P,dep]));wings.append((wa,wb))
    empty=dict(shape_n=len(cohort),shape_pass=False)
    if not cohort:return empty,info
    A,B=np.sum(cohort,axis=0);W,V=np.sum(wings,axis=0)
    # Fixed half-normal prior and symmetric prior over 12 one-sided pulses.
    log=bf(A,B,2800.);wing=V/np.sqrt(max(W,1.e-20))
    shape=log[0]-logsumexp(log[2:])+np.log(len(log)-2.)
    imp=log[0]-log[1]
    z=B[0]/A[0]**.5
    nstrong=sum(int(e['kept']and e['z']>=1.)for e in info)
    score=(len(cohort)>=3 and nstrong>=2 and z>=4. and wing>=1.6 and imp>=0. and shape>=0.)
    return dict(shape_n=len(cohort),shape_z=z,shape_depth=B[0]/A[0],shape_wing=wing,ln_impulse=imp,
           ln_pulses=shape,ln_best=log[0]-max(log[1:]),shape_strong=nstrong,shape_pass=bool(score)),info

def challenge(a,v):
    clean=stack(a.clean,v)
    result,events0=morph(clean,v,a.marked)
    basic=statistic(stack(a.basic,v),v);strict=statistic(stack(a.strict,v),v)
    result.update(basic_z=basic['z'],basic_n=basic['n'],strict_z=strict['z'],strict_n=strict['n'],
                  basic_drop=basic['drop'],strict_drop=strict['drop'])
    result['status_pass']=bool(basic['z']>=3. and basic['drop']>=1.5 and (strict['n']<2 or strict['z']>=1.5))
    result['profile_pass']=bool(result['status_pass']and result['shape_pass'])
    return result,events0
