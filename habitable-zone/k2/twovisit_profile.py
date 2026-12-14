"""Multi-visit morphology and status challenge. A single amplitude fits every eligible event."""
import numpy as np
from scipy.special import logsumexp
from compacts_profile import stack
from deep_diagnostics import events,summary
from anchored_model import kernel,projection,bf,centers
from search import CAD
def auxiliary(g,q):
    valid={c:s for c,s in g.items()if s is not None}
    return summary(events(valid,q))
def one(s,v,marked):
    t=s.t;y=s.y;sg=v['sign'];d=v['duration'];rho=max(s.rho,0.)
    for cycle,tc in centers(t,v['period'],v['epoch']):
        matched=kernel(t,tc,d)
        if matched is None:continue
        ii,x,H,cover=matched
        gap=float(min(abs(marked-tc),default=1000.))
        K=projection(x,s.sig,rho)
        B=H.T@K@(-sg*y[ii])
        A=np.maximum(0.,np.einsum('ij,ij->j',H,K@H))
        if A[0]<1.e-16:continue
        k=np.arange(len(x))!=np.argmin(abs(x));h=H[k,0]
        J=projection(x[k],s.sig,rho)
        W=max(0.,h@J@h);V=h@J@(-sg*y[ii][k])
        z=B[0]/np.sqrt(A[0]);wing=V/np.sqrt(max(1.e-20,W))
        info=dict(campaign=s.c,cycle=cycle,center=tc,gap_flag=gap,kept=bool(gap>.5*(d+CAD)),coverage=cover,
               depth=B[0]/A[0],error=A[0]**-.5,z=z,wing=wing,n=len(ii))
        yield info,A,B,W,V
def challenge(a,v):
    q={c:stack(b.clean,v)for c,b in a.items()}
    b=auxiliary({c:stack(k.basic,v)for c,k in a.items()},v)
    s=auxiliary({c:stack(k.strict,v)for c,k in a.items()},v)
    status=b['z']>=3. and b['drop']>=1.5 and (s['n']<2 or s['z']>=1.5)
    result=dict(basic_z=b['z'],basic_n=b['n'],basic_drop=b['drop'],strict_z=s['z'],strict_n=s['n'],
             strict_drop=s['drop'],status_pass=bool(status),shape_n=0,shape_pass=False,profile_pass=False)
    events0=[];P=[];Z=[];W=[];V=[]
    for c,r in q.items():
        ii=[];out=[]
        if r is not None:
            for m,i,z,w,g in one(r,v,a[c].marked):
                events0.append(m)
                if m['kept']:
                    ii.append(i[0]);out.append(z[0])
                    P.append(i);Z.append(z);W.append(w);V.append(g)
        result[f'profile{c}_n']=len(ii)
        result[f'profile{c}_z']=sum(out)/np.sqrt(max(1.e-20,sum(ii)))
    if not P:return result,events0
    A=np.sum(P,axis=0);B=np.sum(Z,axis=0)
    log=bf(A,B,2800.);wing=sum(V)/np.sqrt(max(1.e-20,sum(W)))
    delta=log[0]-logsumexp(log[2:])+np.log(len(log)-2.)
    imp=log[0]-log[1]
    z=B[0]/np.sqrt(A[0]);depth=B[0]/A[0]
    count=sum(e['kept']and e['z']>=1. for e in events0)
    each=min(result[f'profile{c}_z']for c in q)
    passed=(len(P)>=3 and count>=2 and each>=1.60 and z>=4. and wing>=1.6 and imp>=0. and delta>=0.)
    result.update(shape_n=len(P),shape_z=z,shape_depth=depth,shape_wing=wing,shape_strong=count,shape_visit=each,
          ln_impulse=imp,ln_pulses=delta,ln_best=log[0]-max(log[1:]),shape_pass=bool(passed),profile_pass=bool(passed and status))
    return result,events0
