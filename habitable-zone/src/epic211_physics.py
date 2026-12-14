"""Common exposures and uncertainties for planet and equal-star eclipse comparisons."""
from epic211_archive import *
import setuptools
from batman import _quadratic_ld
import emcee
from scipy.optimize import least_squares
from scipy.linalg import cholesky,solve_triangular,block_diag
from select_stars import hz_bound
import time
OUT=BASE/'physical'
CAD=.02043348
AU_PER_SUN=695700./149597870.7
BACK=695700./6378.1
ANCHOR=2308.504583251346
PER=26.671524360371727
DIST_MOD=5*np.log10(100./(12.590340666508022+.06761530348774909))
K0=11.249-DIST_MOD
S_K=.020
S_R=.029
S_M=.022
def mann(k):
    # Mann et al 2019 Table 6, no Fe/H, order 5. 2015 corrected Table 1.
    m=10.**np.polynomial.polynomial.polyval(k-7.5,[-.642,-.208,-8.43e-4,.00787,.000142,-.000213])
    r=1.9515-.352*k+.0168*k*k
    return m,r
def semimajor(m,p):return (m*(p/365.2568983)**2)**(1./3.)
def table(src,omit=(),sigma=1.,degree=1):
    q=pd.read_csv(J/'event_photometry.csv')
    q=q[(q.source==src)&~q.cycle.isin(omit)].copy()
    mats=[]
    for j,f in q.groupby('cycle',sort=False):
        t=f.obs_dt_d.to_numpy()
        sig=f.white_ppm.iloc[0]*sigma;red=f.red_ppm.iloc[0]*sigma
        V=np.eye(len(t))*sig**2+red**2*np.exp(-abs(t[:,None]-t)/.025)
        w=solve_triangular(cholesky(V,lower=True),np.eye(len(t)),lower=True)
        b=np.vander(t,degree+1)
        A=w@b
        H=w-A@np.linalg.lstsq(A,w,rcond=None)[0]
        mats.append(H)
    W=block_diag(*mats)
    assert q.cycle.is_monotonic_increasing
    t=q.bkjd.to_numpy()-(ANCHOR+q.cycle.to_numpy()*PER)
    assert q.cycle.nunique()>=3
    return t,q.cycle.to_numpy(),W,q.delta_ppm.to_numpy()
def occult(z,k,u1,u2):
    z=z.ravel();valid=z<1.+k
    f=np.zeros(z.size)
    if np.any(valid):
        vals=_quadratic_ld._quadratic_ld(np.ascontiguousarray(z[valid],dtype=float),k,u1,u2,1)
        f[valid]=1.-vals
    return f
class Trial:
    def __init__(self,src='FCOR',omit=(),sigma=1.,degree=1,exposures=21,dilution=1.,twin=False,speed=0.,scale=1.,ld=(.50,.25)):
        t,j,w,y=table(src,omit,sigma,degree)
        self.scale=scale
        self.t=t;self.j=j
        self.w=w;self.y=w@y
        self.samples=exposures
        self.tgrid=t[:,None]+(.5+np.arange(exposures)-.5*exposures)*CAD/exposures
        self.twin=twin;self.speed=speed;self.dilution=dilution;self.ld=ld
        self.dim=8+int(not twin)+int(speed>0.)
    def components(self,q):
        d0,d43,dk,dm,dr,a,c,tr=q[:8]
        u1=self.ld[0]+.12*a
        u2=self.ld[1]+.10*c
        p=PER+(d43-d0)/43.;e=ANCHOR+d0
        mk=K0+S_K*dk+2.5*np.log10(1.+self.twin)
        m,r=mann(mk)
        m*=1.+S_M*dm;r*=self.scale*(1.+S_R*dr)
        g=np.exp(q[-1]*self.speed) if self.speed else 1.
        per=p*(1.+self.twin)
        ax=semimajor(m*(1.+self.twin),per)
        ar=ax/AU_PER_SUN/r
        if self.twin:k=1.;b=2.-np.exp(tr)
        else:k=np.exp(q[8]);b=tr*(1.+k)
        return e,p,per,m,r,u1,u2,g,ax,ar,k,b
    def model(self,q,components=None):
        e,p,per,m,r,u1,u2,g,ax,ar,k,b=self.components(q)if components is None else components
        x=(self.tgrid-(q[0]+(q[1]-q[0])*self.j[:,None]/43.))
        z=np.sqrt(b*b+(ar*ar-b*b)*np.sin(x*(2.*np.pi*g/per))**2)
        loss=occult(z,k,u1,u2).reshape(z.shape).mean(1)
        return -1.e6*loss*self.dilution/(1.+self.twin)
    def resid(self,q):
        f=self.w@self.model(q)-self.y
        prior=np.r_[q[2:7],q[-1:]] if self.speed else q[2:7]
        return np.r_[f,prior]
    def logp(self,q):
        if abs(q[0])>.029 or abs(q[1])>.029 or np.max(abs(q[2:7]))>5.:return -np.inf
        if self.twin:
            if not -7.<q[7]<-.3:return -np.inf
        elif not (0.<=q[7]<1. and -5.8<q[8]<-1.1):return -np.inf
        if self.speed and abs(q[-1])>3.5:return -np.inf
        par=self.components(q)
        u1,u2=par[5:7]
        if u1<0. or u1+2.*u2<0. or u1+u2>=.9999:return -np.inf
        f=self.w@self.model(q,par)-self.y
        val=-.5*(f@f+q[2:7]@q[2:7]+(q[-1]**2 if self.speed else 0.))
        return val if np.isfinite(val)else -np.inf
    def fit(self):
        init=[0.,0.,0.,0.,0.,0.,0.]
        lo=[-.029,-.029,-4.,-4.,-4.,-2.,-2.]
        hi=[.029,.029,4.,4.,4.,1.1,1.1]
        if self.twin:lo+=[-7.];hi+=[-.3]
        else:lo+=[0.,-5.8];hi+=[.99999,-1.1]
        if self.speed:lo+=[-3.5];hi+=[3.5]
        candidates=[]
        for z in ([-2.60,-3.1] if self.twin else [.78,.64,.94,.985]):
            seed=init+([z]if self.twin else [z,-3.46])+([0.]if self.speed else [])
            candidates.append(least_squares(self.resid,seed,bounds=(lo,hi),x_scale='jac',diff_step=1.e-5))
        res=min(candidates,key=lambda r:r.cost)
        if not np.isfinite(self.logp(res.x)):
            from scipy.optimize import minimize
            scale=np.ones(self.dim)
            scale[:2]=.01
            scale[7]=.15
            def fun(u):
                vec=self.resid(u*scale)
                return vec@vec
            def constraint(u):
                u1,u2=self.components(u*scale)[5:7]
                return np.array([u1,u1+2*u2,.9998-u1-u2])
            ans=minimize(fun,res.x/scale,method='SLSQP',bounds=list(zip(np.array(lo)/scale,np.array(hi)/scale)),
                         constraints=[dict(type='ineq',fun=constraint)],options={'maxiter':200,'ftol':1.e-8})
            if not ans.success or not np.isfinite(self.logp(ans.x*scale)):raise ValueError(ans.message)
            return ans.x*scale
        return res.x
    def summarize(self,q):
        e,p,per,m,r,u1,u2,g,ax,ar,k,b=self.components(q)
        def duration(a):
            v=np.sqrt(max(0.,a*a-b*b)/(ar*ar-b*b))
            return np.arcsin(v)*per/np.pi/g*24.
        t14=duration(1.+k);t23=duration(1.-k)
        depth=occult(np.array([b]),k,u1,u2)[0]*1.e6*self.dilution/(1.+self.twin)
        y=self.w@self.model(q)-self.y
        return dict(epoch=e,period=p,m_star=m,r_star=r,u1=u1,u2=u2,g=g,a_au=ax,a_r=ar,r_ratio=k,b=b,
              t14_h=t14,t23_h=t23,rp=k*r*BACK,max_depth_ppm=depth,chi_data=y@y,chi_penalized=-2.*self.logp(q),null=self.y@self.y)
def compare():
    OUT.mkdir(exist_ok=True,parents=True)
    cases=[('primary',{}),('quadratic',dict(degree=2)),('drop_01',dict(omit=(0,1))),
           ('K2SFF',dict(src='K2SFF')),('PDC',dict(src='PDC')),('high_noise',dict(sigma=1.3)),
           ('extra_light',dict(dilution=.9)),('larger_radius',dict(scale=1.10)),
           ('strong_limb',dict(ld=(.65,.21))),('finer',dict(exposures=61))]
    cases.extend(('omit_'+str(j),dict(omit=(j,)))for j in np.unique(table('FCOR')[1]))
    out=[]
    for kind,options in cases:
        for tw in [False,True]:
            fit=Trial(twin=tw,**options)
            q=fit.fit();r=fit.summarize(q)
            out.append(dict(case=kind,twin=tw,**r))
        print(kind,'planet/twin chi and twin penalty',*[round(x['chi_penalized'],2)for x in out[-2:]],round(out[-1]['chi_penalized']-out[-2]['chi_penalized'],2),flush=True)
    pd.DataFrame(out).to_csv(OUT/'comparison.csv',index=False)
if __name__=='__main__'and sys.argv[1]=='compare':compare()
def chain(label,seed,steps=2600,**cfg):
    np.random.seed(seed)
    rng=np.random.default_rng(seed)
    fit=Trial(exposures=17,**cfg)
    init=fit.fit()
    scale=np.array([.003,.003,.5,.5,.6,.55,.5,.018,.087]+([.05] if fit.speed else []))
    coords=[]
    while len(coords)<40:
        q=init+rng.normal(size=fit.dim)*scale
        if np.isfinite(fit.logp(q)):coords.append(q)
    sampler=emcee.EnsembleSampler(len(coords),fit.dim,fit.logp)
    sampler.run_mcmc(np.array(coords),steps,progress=False)
    burn=steps//3
    arr=sampler.get_chain(discard=burn)
    tau=sampler.get_autocorr_time(discard=burn,tol=0)
    idx=rng.choice(arr.shape[0]*arr.shape[1],8192,replace=False)
    rows=[arr.reshape(-1,fit.dim)[j]for j in idx]
    frame=pd.DataFrame([fit.summarize(q)for q in rows])
    for temp,sd in [(3500,80),(3500,150),(3400,100),(3600,100)]:
        ts=rng.normal(temp,sd,len(frame));sf=frame.r_star**2*(ts/5772.)**4/frame.a_au**2
        rv,rg,mg,em=hz_bound(ts)
        suf=f'{temp}_{sd}'
        frame['S_'+suf]=sf;frame['opt_'+suf]=((sf<rv)&(sf>em)).astype(float)
        frame['cons_'+suf]=((sf<rg)&(sf>mg)).astype(float)
    frame['grazing']=((frame.b+frame.r_ratio)>1.).astype(float)
    frame['sub16']=(frame.rp<=1.6).astype(float)
    frame['sub25']=(frame.rp<=2.5).astype(float)
    result=frame.quantile([.005,.025,.16,.5,.84,.975,.995]).T
    result['mean']=frame.mean()
    result['sd']=frame.std()
    result.to_csv(OUT/(label+'_summary.csv'))
    frame.iloc[:2048].to_csv(OUT/(label+'_draws.csv'),index=False,float_format='%.10g')
    info=dict(seed=seed,options=cfg,steps=steps,discard=burn,walkers=len(coords),
        accept=np.mean(sampler.acceptance_fraction),tau=tau.tolist(),effective=arr.shape[0]*arr.shape[1]/max(tau),
        chain_splits=[np.median(block[:,:,-1 if not fit.speed else -2],axis=(0,1))for block in np.array_split(arr,4)])
    (OUT/(label+'_quality.json')).write_bytes(emit(info))
    print(label,info,flush=True)
    print(result.loc[['rp','b','a_au','t14_h','S_3500_80','opt_3500_80','cons_3500_80','sub16','sub25','grazing']].round(4).to_string(),flush=True)
if __name__=='__main__'and sys.argv[1]=='chains':
    OUT.mkdir(exist_ok=True,parents=True)
    chain('circular',211904757,steps=3200)
    chain('speed',211904758,steps=4000,speed=.16)
    chain('diluted',211904759,steps=3000,dilution=.90)
    chain('without_01',211904760,steps=3000,omit=(0,1))
