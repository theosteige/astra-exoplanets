"""Noise posterior proposals for coupled physical orbit tests.
Condition both velocity hypotheses on an equal treatment of b and c. Sample
covariance parameters under a mixture with all four *linear* velocity fits.
All four components are divided back out before applying the new N-body curves.
"""
import numpy as np,pandas as pd,time,sys
from hip_rv_bayes import Model,DST,rvwave,density,data,logsumexp,softmax
from hip_joint_activity import Joint,J as ACT
from scipy.special import log_ndtr
from scipy.stats import qmc
from scipy.linalg import cholesky,solve_triangular
from pathlib import Path
P=Path('results/hip8152/dynamics/coupled')
COV=P/'cov';COV.mkdir(exist_ok=True,parents=True)
bias=np.array([0.,4.,1.,5.])
NAMES=['bc','bcL','bcs','bcsL']
def mixture(points):
    n=len(points)
    a,m0,s0,b,m1,s1=points.T
    q=np.column_stack([np.zeros(n),.5*(m0/s0)**2+np.log(s0/5.),b-a,b-a+.5*(m1/s1)**2+np.log(s1/5.)])
    mx=logsumexp(q-bias,axis=1)
    return a+mx,q-mx[:,None]
def stats(test,vals,seed):
    l,r=mixture(vals);p=softmax(l)
    u=np.column_stack([log_ndtr(vals[:,1]/vals[:,2]),log_ndtr(vals[:,4]/vals[:,5])])
    bf=logsumexp(l[:,None]+r[:,1::2]+np.log(2.)+u,axis=0)-logsumexp(l[:,None]+r[:,::2],axis=0)
    return dict(test=test,seed=seed,n=len(l),ess=1./(p@p),maxw=p.max(),lnBF=bf[0],lnBF_s=bf[1])
def generate(test,start=771191,reps=6,power=16,nout=2048):
    model=Model(test)
    assert model.k0==5.
    fn=COV/(test+'.parquet')
    if fn.exists():return
    out=[];tic=time.monotonic();tab=[]
    for seed in range(start,start+reps):
        z=model.prior(qmc.Sobol(d=model.dim,scramble=True,seed=seed).random_base2(power))
        values=np.array([model.eval(x)for x in z])
        model.verify(z[0],values[0])
        l,v=mixture(values)
        # Resample within each scramble. Reproducible randomized stratification.
        rng=np.random.default_rng(seed+3485)
        cum=np.cumsum(softmax(l));cum[-1]=1.
        ix=np.searchsorted(cum,(np.arange(nout)+rng.random())/nout)
        ix=ix[rng.permutation(nout)]
        row=stats(test,values,seed)
        tab.append(row)
        d=pd.DataFrame(np.c_[z[ix],v[ix]],columns=['jK','jV','amp','tau','P','gamma','ratio']+NAMES)
        d['seed']=seed;d['index']=ix
        out.append(d)
        print('noise',test,seed,round(row['lnBF'],3),round(row['lnBF_s'],3),'ESS',round(row['ess'],1),'max',round(row['maxw'],5),'time',round(time.monotonic()-tic,1),flush=True)
    pd.DataFrame(tab).to_csv(COV/(test+'_info.csv'),index=False)
    pd.concat(out,ignore_index=True).to_parquet(fn,index=False)
def read(test,seed=318463,n=768):
    rng=np.random.default_rng(seed)
    if (ACT/(test+'_posterior.parquet')).exists():
        m=Joint(test)
        x=pd.read_parquet(ACT/(test+'_posterior.parquet'))
        df=x.iloc[rng.choice(len(x),n,replace=False)]
        m.coord=df.iloc[:,:11].to_numpy()
        m.obs_vector=m.obs;m.frame=m.fram
        m.a0=m.a
    else:
        m=Model(test)
        x=pd.read_parquet(COV/(test+'.parquet'))
        # balance randomized quadrature runs
        assert n%x.seed.nunique()==0
        df=pd.concat([g.iloc[rng.choice(len(g),n//x.seed.nunique(),replace=False)]for _,g in x.groupby('seed')])
        df=df.iloc[rng.permutation(len(df))]
        m.coord=df.iloc[:,:7].to_numpy()
        m.obs_vector=m.y
        m.a0=density(data('tell' in test.split('_')[1:]),test)
    m.parts=df[NAMES].to_numpy()
    assert np.abs(logsumexp(m.parts-bias,axis=1)).max()<1.e-8
    m.pad=len(m.obs_vector)-m.n
    m.waves=np.column_stack([np.r_[rvwave(m.t,*m.frame[k]),np.zeros(m.pad)]for k in ('b','c','L','s')])
    m.free=25.*(m.waves[:,:2]@m.waves[:,:2].T)
    return m
def gram(m,i,basis=None,check=False):
    # Covariance excluding the two analytic planet templates. Retains all
    # offsets, activity, noise, and any other nuisance terms.
    c=m.kernel(m.coord[i])-m.free
    low=cholesky(c,lower=True,check_finite=False)
    U=np.column_stack([m.obs_vector,m.waves])
    Z=solve_triangular(low,U,lower=True,check_finite=False)
    b=Z.T@Z
    def marginal(k):
        g=b[1:k+1,1:k+1]+.04*np.eye(k)
        v=b[0,1:k+1]
        return .5*(v@np.linalg.solve(g,v)-2.*np.log(np.diag(cholesky(25.*g,lower=True))).sum())
    # Reconstruct the actual importance proposal from the four components.
    delta=marginal(2)-m.parts[i,0]
    if check:
        for j,q in enumerate([[0,1],[0,1,2],[0,1,3],[0,1,2,3]]):
            w=m.waves[:,q]
            L=cholesky(c+25.*w@w.T,lower=True)
            z=solve_triangular(L,m.obs_vector,lower=True)
            term=np.log(low.diagonal()/L.diagonal()).sum()+.5*(b[0,0]-z@z)
            assert abs(term-delta-m.parts[i,j])<1.e-5,(term,delta,m.parts[i])
    if basis is None:basis=np.eye(m.n)
    H=solve_triangular(low,np.vstack((basis,np.zeros((m.pad,basis.shape[1])))),lower=True,check_finite=False)
    return H.T@H,H.T@Z[:,0],delta,c
def verify(test,n=12):
    m=read(test,n=n)
    rng=np.random.default_rng(45647)
    errors=[]
    for j in range(n):
        A,b,delta,c=gram(m,j,check=True)
        v=m.waves[:m.n,:2]@np.array([2.61,2.72])+rng.normal(size=m.n)
        y=m.obs_vector-np.r_[v,np.zeros(m.pad)]
        ll=-.5*(np.linalg.slogdet(c)[1]+y@np.linalg.solve(c,y))
        k=c+m.free
        phi=-.5*(np.linalg.slogdet(k)[1]+m.obs_vector@np.linalg.solve(k,m.obs_vector))
        diff=ll-phi+m.parts[j,0]
        approx=b@v-.5*v@(A@v)-delta
        errors.append(abs(diff-approx))
    print(test,'max_err',max(errors),flush=True)
    assert np.isfinite(errors).all() and max(errors)<1.e-5
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg.startswith('test:'):verify(arg.split(':')[1])
        else:
            test,*v=arg.split(':')
            generate(test,*map(int,v))
            verify(test)
