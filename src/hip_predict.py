"""Predict one transit window from the others. Local, conditioned on the period mode.
An independently flexible Matérn-3/2 process and a scale on white errors are allowed
under both hypotheses, even under the noise-only hypothesis. The window and model
families were selected in a retrospective analysis. Do not multiply predictive ratios.
"""
from hip_chain import *
from hip_newseg import replace
from scipy.special import softmax,logsumexp
from scipy.stats import qmc
from hip_rv_bayes import trunc
from scipy.linalg import cho_solve
import time
CV=OUT/'prediction'
CV.mkdir(exist_ok=True)
def inputs(sec,source='hybrid',degree=1,high=False):
    othersname=('primary_gp' if sec==97 else f'hybrid_gp_omit{sec}')
    if high:
        assert sec==97
        othersname='primary_gp_high'
    assert (DRAWS/(othersname+'_params.csv')).is_file()
    q=load(othersname);assert len(q)>10000
    trials=replace(getseg(degree=degree),source,degree)
    s=next(v for v in trials if v.sec==sec)
    assert f'lnerr_{sec}' not in q
    q['time']=q.t0+s.cycle*q.p
    return q,s,othersname
def likelihood(s,p,k,b,d,u,v,tc,lnerr,amp,rho,explicit=False):
    theta=transit(s.t-tc,p,k,b,d,u,v)
    Y=np.column_stack([s.y,s.y-theta,s.X])
    var=s.err**2*np.exp(2.*lnerr)
    term=terms.Matern32Term(sigma=amp,rho=rho)
    if not explicit:
        gp=GaussianProcess(term);gp.compute(s.x,diag=var)
        driver.solve_lower(gp._t,gp._c,gp._U,gp._W,Y,Y)
        z=Y.T@(Y/gp._d[:,None])
        ld=np.log(gp._d).sum()
    else:
        A=term.get_value(s.x[:,None]-s.x[None,:])+np.diag(var)
        L=cholesky(A,lower=True)
        B=solve_triangular(L,Y,lower=True)
        z=B.T@B;ld=2.*np.log(np.diag(L)).sum()
    C=z[2:,2:];xo=z[2:,:2]
    cost=np.diag(z)[:2]-np.sum(xo*np.linalg.solve(C,xo),axis=0)
    return -.5*(cost+ld+np.linalg.slogdet(C)[1])
def simulate(sec,source='hybrid',degree=1,power=13,reps=4,seed=5001,high=False):
    tic=time.monotonic()
    q,s,train=inputs(sec,source,degree,high)
    # Multiple independently scrambled integrations over noise priors, with independent
    # predictions sampled from the pooled training posterior. Null and signal paired.
    x=q[['p','k','impact','dur','u','v','time']].values
    tm=q.time.values
    e0=np.quantile(tm,[.025,.16,.5,.84,.975])
    depths=np.quantile(q.k2_ppm,[.16,.5,.84])
    stats=[];ls=[];ms=[];zs=[]
    for j in range(reps):
        vv=qmc.Sobol(3,scramble=True,seed=seed+j).random_base2(power)
        logerr=trunc(vv[:,0],0.,.15,-.75,.75)
        amp=np.exp(trunc(vv[:,1],np.log(75.),1.35,-2.,8.))
        rho=np.exp(np.log(.0125)*(1.-vv[:,2]))
        ids=np.random.default_rng(seed+145+j).integers(len(q),size=len(vv))
        A=np.column_stack([x[ids],logerr,amp,rho])
        a=np.array([likelihood(s,*r) for r in A])
        if j==0:
            diff=a[0]-likelihood(s,*A[0],explicit=True)
            assert abs(diff).max()<2.e-5,diff
        v=logsumexp(a,axis=0)-np.log(len(a));stats.append(v)
        ls.append(a);ms.append(A[:,6]);zs.append(A[:,7:])
    total=np.vstack(ls);ctime=np.hstack(ms);params=np.vstack(zs)
    W=softmax(total,axis=0)
    avg=logsumexp(total,axis=0)-np.log(len(total))
    ell=np.array(stats);se=np.std(ell[:,1]-ell[:,0],ddof=1)/np.sqrt(reps)
    rate=1./(W*W).sum(0)
    out=dict(test=source,degree=degree,sec=sec,cycle=s.cycle,product=s.ap,n=s.n,trained=train,
             seed=seed,rep=reps,log2N=power,ndraw=len(total),pred_mid=e0[2],q025=e0[0],q975=e0[4],minus_min=1440*(e0[2]-e0[1]),plus_min=1440*(e0[3]-e0[2]),
             pred_area=depths[1],lnZ0=avg[0],lnZ1=avg[1],dln=avg[1]-avg[0],seMC=se,
             neff0=rate[0],neff1=rate[1],largest0=W[:,0].max(),largest1=W[:,1].max(),lo=min(ell[:,1]-ell[:,0]),hi=max(ell[:,1]-ell[:,0]))
    for i in [0,1]:
        out.update({f'w{z}_{i}':float(params[:,k]@W[:,i]) for k,z in enumerate(['lnerr','amp','rho'])})
    out.update(post_mid=ctime@W[:,1],elapsed=time.monotonic()-tic)
    dest=CV/(f'cv_{source}_{sec}_{degree}_{train}_{seed}.json')
    dest.write_text(json.dumps(out,indent=1,default=lambda z:z.item()))
    print('CV',sec,source,degree,train,np.round([out[n] for n in ['pred_mid','minus_min','plus_min','dln','seMC','neff0','neff1','elapsed']],4),flush=True)
    return out
def collect():
    a=pd.DataFrame([json.loads(p.read_text()) for p in sorted(CV.glob('cv_*.json'))])
    a.to_csv(OUT/'cv_predict.csv',index=False)
    print(a[['test','sec','degree','trained','pred_mid','dln','seMC','neff0','neff1','largest0','largest1']].round(3).to_string(index=False))
if __name__=='__main__':
    import sys
    for cmd in sys.argv[1:]:
        sec,src,deg,p,reps,sd,h=cmd.split(':')
        simulate(int(sec),src,int(deg),int(p),int(reps),int(sd),bool(int(h)))
    collect()

