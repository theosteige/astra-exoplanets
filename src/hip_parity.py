"""Are every other losses deeper? Nested alternatives to the reference GP.
Conditional on an orbit and nuisance parameters, the Gaussian log likelihood
is exactly quadratic in fractional alternating depth d. Marginalize d analytically.
Compare the evidence either by reweighting common-depth posterior samples or
by sampling the marginalized alternative and taking an inverse expectation.
"""
from hip_chain import *
from scipy.special import log_ndtr,ndtr,softmax,logsumexp,ndtri
from scipy.optimize import brentq
import sys
DST=OUT/'parity'
DST.mkdir(exist_ok=True)
def integrate(a,b,width=np.inf):
    prec=1./width**2
    sd=1./np.sqrt(b+prec)
    mean=a*sd**2
    # log P(-1 < D < +1 | mean, sd), stable even if mean lies outside.
    high=(1.-abs(mean))/sd;low=(-1.-abs(mean))/sd
    top=log_ndtr(high)
    mass=top+np.log1p(-np.exp(log_ndtr(low)-top))
    prior=np.log(2.) if np.isinf(width) else np.log(width*np.sqrt(2.*np.pi)*(2.*ndtr(1./width)-1.))
    lrm=.5*a*mean+np.log(sd)+.5*np.log(2.*np.pi)+mass-prior
    return lrm,mean,sd
def qmix(mu,s,weight):
    # Direct evaluations in the posterior bulk with an effectively negligible floor.
    u=ndtr((-1.-mu)/s)
    Z=np.maximum(1.e-30,ndtr((1.-mu)/s)-u)
    def cdf(x):return weight@np.clip((ndtr((x-mu)/s)-u)/Z,0.,1.)
    if cdf(1.)<.99:raise ValueError('CDF saturation')
    return [brentq(lambda x:cdf(x)-q,-1.,1.)for q in (.025,.16,.5,.84,.975)]+[cdf(0.)]
class Alternating(Fit):
    def __init__(self,name,width=np.inf):
        super().__init__(name)
        self.sign=1.-2.*np.mod(self.cy,2)
        self.width=width
        self.diagnostic=False
        self.nbase=self.X.shape[1]
        assert self.gp and self.lab=='long' and len(self.group)==len(self.s)
    def likelihood(self,r,lnerr,noise,explicit=False):
        # r = y - m where m is negative in transit. Desired residual is r + d*(r-y)*sign.
        v=(r-self.y)*self.sign
        if explicit:
            fun=lambda d:Fit.likelihood(self,r+d*v,lnerr,noise,explicit=True)
            l0=fun(0.)
            l1=fun(1.);lm=fun(-1.)
            slope=.5*(l1-lm)
            curvature=2.*l0-l1-lm
        else:
            diag=self.s2*np.exp(2.*lnerr)[self.idx]
            Y=np.column_stack([r,v,self.X])
            amp,rho=np.exp(noise)
            gp=GaussianProcess(terms.Matern32Term(sigma=amp,rho=rho))
            gp.compute(self.tt,diag=diag)
            driver.solve_lower(gp._t,gp._c,gp._U,gp._W,Y,Y)
            den=gp._d
            stats=np.stack([self.mean((z/den)[:,None]*Y)for z in Y.T],axis=1)
            A=stats[:,2:,2:]
            B=stats[:,2:,:2]
            T=stats[:,:2,:2]-stats[:,:2,2:]@np.linalg.solve(A,B)
            W=T.sum(0)
            l0=-.5*(W[0,0]+np.log(den).sum()+np.linalg.slogdet(A)[1].sum())
            slope=-W[0,1];curvature=W[1,1]
        self.a=slope;self.b=curvature;self.ll0=l0
        if self.diagnostic:return l0
        if curvature<1.e-18:return l0
        return l0+integrate(slope,curvature,self.width)[0]
    def check(self,x):
        self.diagnostic=True
        z=self.logp(x);a,b=self.a,self.b
        y=Fit(self.name).logp(x)
        assert abs(z-y)<1.e-5,(z,y)
        self.diagnostic=False
        l=self.logp(x,True);m=self.logp(x)
        assert np.max(abs(np.array([l-m,self.a-a,self.b-b])))<1.e-4
        from scipy.integrate import quad
        den=2 if np.isinf(self.width) else self.width*np.sqrt(2.*np.pi)*(2*ndtr(1/self.width)-1)
        assert abs(np.log(quad(lambda u: np.exp(a*u-.5*(b+self.width**-2)*u*u),-1,1)[0]/den)-(m-y))<1.e-5
        print('checks',self.name,'delta logL',round(l-m,7),'curvature',round(b,2),flush=True)

def cache(obj,Z,ix):
    obj.diagnostic=True
    A=np.empty((len(Z),2))
    for j,x in enumerate(Z):
        l=obj.logp(x)
        if not np.isfinite(l):raise ValueError(x)
        A[j]=[obj.a,obj.b]
    obj.diagnostic=False
    dep=np.array([(1.-batman._quadratic_ld._quadratic_ld(np.array([x[3]]),x[2],x[4],x[5],1)[0])*1.e6 for x in Z])
    return pd.DataFrame(dict(a=A[:,0],b=A[:,1],dep=dep,ens=ix))
def common(name,n=8192,seed=2461192):
    obj=Alternating(name)
    f=load(name)
    assert f.ensemble.nunique()==4 and np.isfinite(f[obj.pnames].values).all()
    cols=[]
    start=time.time()
    for j in range(4):
        x=f[f.ensemble==j][obj.pnames].sample(n=n//4,random_state=seed+j).values
        if j==0:obj.check(x[0])
        cols.append(cache(obj,x,j))
    df=pd.concat(cols,ignore_index=True)
    df.to_parquet(DST/(name+'_base.parquet'))
    print(name,'base',n,round(time.time()-start,1),flush=True)
    return report(name,df,False)
def alt(name,nstep=4200,burn=1200,nwalk=44,reps=4,seed=418016):
    obj=Alternating(name)
    cols=[];stats=[];diag=[]
    start=time.time()
    f=load(name)
    for j in range(reps):
        np.random.seed(seed+j);x0=f[f.ensemble==j][obj.pnames].sample(n=nwalk,random_state=seed+j).values
        if j==0:obj.check(x0[0])
        run=emcee.EnsembleSampler(nwalk,obj.np,obj.logp,moves=[(emcee.moves.StretchMove(a=1.75),.7),(emcee.moves.DEMove(),.3)])
        run.run_mcmc(x0,nstep,progress=False)
        ac=run.get_autocorr_time(discard=burn,tol=0)
        z=run.get_chain(discard=burn)
        diag.extend(z[:2*(len(z)//2)].reshape(2,-1,obj.np))
        x=run.get_chain(discard=burn,flat=True,thin=8)
        t=cache(obj,x,j)
        t=pd.concat([pd.DataFrame(x,columns=obj.pnames),t],axis=1)
        t.to_parquet(DST/(name+f'_alt{j}.parquet'))
        cols.append(t)
        stats.append(dict(test=name,ensemble=j,w=nwalk,s=nstep,burn=burn,maxTau=max(ac),accept=run.acceptance_fraction.mean(),seed=seed+j))
        print('sampled',name,j,'accept',round(stats[-1]['accept'],2),'tau',round(max(ac),1),'time',round(time.time()-start,1),flush=True)
    rhatvals={p:rhat(np.stack(diag)[:,:,i])for i,p in enumerate(obj.pnames)}
    pd.DataFrame([rhatvals]).to_csv(DST/(name+'_rhat.csv'),index=False)
    pd.DataFrame(stats).to_csv(DST/(name+'_diag.csv'),index=False)
    return report(name,pd.concat(cols,ignore_index=True),True)
def summary(C,width,isalt,seed=31949):
    rng=np.random.default_rng(seed)
    a=C.a.values;b=C.b.values
    lr,m,s=integrate(a,b,width)
    # Alternative draws use the *uniform* signal prior.
    den=integrate(a,b,np.inf)[0] if isalt else np.zeros_like(a)
    numer=lr-den
    lw=softmax(numer)
    diff=logsumexp(numer)-logsumexp(-den)
    ratio=[]
    for i in range(4):
        sel=C.ens.values==i
        ratio.append(logsumexp(numer[sel])-logsumexp(-den[sel]))
    q=qmix(m,s,lw)
    idx=rng.choice(len(C),size=64000,p=lw)
    u=rng.uniform(ndtr((-1-m[idx])/s[idx]),ndtr((1-m[idx])/s[idx]))
    delta=m[idx]+s[idx]*ndtri(u)
    y0=C.dep.values[idx]*(1.+delta)
    y1=C.dep.values[idx]*(1.-delta)
    d=dict(draws=len(C),prior='uniform' if np.isinf(width) else f'sd{width}',
           ln_alt_over_null=diff,se=np.std(ratio,ddof=1)/2.,
           ess_alt=1./(lw@lw),ess_null=1./np.sum(softmax(-den)**2),max_w=lw.max(),
           q025=q[0],lo=q[1],median=q[2],hi=q[3],q975=q[4],neg=q[5])
    for col,arr in [('dep0',y0),('dep1',y1),('diff',y0-y1)]:
        d.update(dict(zip([col+'_'+k for k in ['q025','lo','mid','hi','q975']],quant(arr))))
    return d
def report(name,C,isalt):
    rows=[]
    for w in [np.inf,.25,.1]:
        r=summary(C,w,isalt)
        rows.append(dict(test=name,source='alt' if isalt else 'base',**r))
    y=pd.DataFrame(rows)
    y.to_csv(DST/(name+('_fromalt' if isalt else '_frombase')+'.csv'),index=False)
    print(y[['test','source','prior','ln_alt_over_null','se','median','lo','hi','neg','diff_mid','diff_lo','diff_hi']].round(3).to_string(index=False),flush=True)
def collect():
    y=pd.concat([pd.read_csv(p)for p in sorted(DST.glob('*_from*.csv'))],ignore_index=True)
    y.to_csv(OUT/'parity.csv',index=False)
if __name__=='__main__':
    for job in sys.argv[1:]:
        name,_,mode=job.partition(':')
        if mode=='alt':alt(name,6400,2000,48)
        elif mode=='full':common(name,32768)
        else:common(name)
    collect()

