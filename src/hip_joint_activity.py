"""Joint velocity–activity model. A latent quasi-periodic GP and normalized
derivative drive the velocities. An indicator per instrument sees the GP.
Inspired by Rajpaul et al. (2015). The activity series are not independent
of the RV spectra. This is a stress test conditional on the transit clock.

Sample a mixture of posterior densities including and excluding the long and
short candidate. Recover the relative evidences as posterior mixture weights.
Analytically marginalize zero-points and signed orbital amplitudes using
Gaussian priors, then obtain the positive-prior BF with a normal tail correction.
"""
from hip_rv_bayes import *
import emcee
from scipy.stats import rankdata
from scipy.special import ndtr,ndtri
import sys
import warnings
J=OUT/'joint_activity'
J.mkdir(exist_ok=True)
param_names=['jK','jV','rv_g','rv_deriv','tau','prot','gamma','sK','sV','nK','nV']
def rank_rhat(a):
    def rh(z):
        p,r=z.shape
        z=ndtri((rankdata(z).reshape(z.shape)-.375)/(z.size+.25))
        return np.sqrt((r-1)/r+z.mean(1).var(ddof=1)/np.mean(z.var(1,ddof=1)))
    return max(rh(a),rh(abs(a-np.median(a))))
def scatter(z):
    return 1.4826022*np.nanmedian(abs(z-np.nanmedian(z)))
def inputs(keys):
    a=data()
    y=np.zeros(len(a))+np.nan
    sig=np.zeros(len(a))+np.nan
    for i,k in enumerate(keys):
        if k in ['shk','shk20','ha','bis','fwhm']:
            z=a[k].values;err=a['e'+k].values if k!='shk20' else np.zeros_like(z)
        else:
            name='activity_raw' if i==0 else 'activity'
            c=pd.read_csv(OUT/'spectra'/'hires'/(name+'.csv'))
            v=a[['t','inst']].merge(c[['t','inst',k,'e'+k]],how='left',on=['t','inst'])
            z=v[k].values;err=v['e'+k].values
        sel=a.I.values==i
        ctr=np.nanmedian(z[sel])
        width=scatter(z[sel])
        ok=sel&np.isfinite(z+err)&(err>=0.)
        ok&=(abs(z-ctr)<4.5*width)
        if ok.sum()<12:raise ValueError((k,i,ok.sum()))
        y[ok]=(z[ok]-ctr)/width;sig[ok]=err[ok]/width
    return a,y,sig
class Joint:
    def __init__(self,name):
        keys=name.split('_')
        self.a,a,er=inputs(keys[:2]);self.name=name;self.opt=keys[2:]
        self.fixed='exact' in self.opt or 'longexact' in self.opt or 'pure' in self.opt
        self.pure='pure' in self.opt
        self.long='long' in self.opt or 'longexact' in self.opt
        self.fram=dict(FR,L=(40.75339437135,4275.91425278))
        d=self.a
        ok=np.isfinite(a+er)
        self.idx=j=np.flatnonzero(ok);n=len(d);m=len(j)
        self.n=n;self.m=m;self.N=n+m
        t=d.t.values
        self.t=t;self.i=I=d.I.values.astype(int);self.ind=I[j]
        self.dt=t[:,None]-t[None,:];self.dt2=self.dt**2
        self.obs=np.r_[d.y.values,a[j]]
        self.diag=np.diag_indices(n+m)
        self.ii=np.ix_(j,j)
        extras=[]
        if 'annual' in self.opt:extras=['P365.25','P182.625','P121.75']
        X,names=build(d,'bc',extras,self.fram)
        X=X*np.array([50.,50.,5.,5.]+[2.]*len(extras)*2)
        act=[]
        for k in [0,1]:
            u=(I[j]==k)
            act.append(15.*u)
            if 'raw' not in self.opt:
                # Allow a trend with RV error (particularly strong for ESPRESSO S).
                z=d.err.values[j]
                act.append(2.*u*(z-z[u].mean())/np.std(z[u]))
            if 'trend' in self.opt:act.append(u*(t[j]-np.median(t[j][u]))/365.*2.)
        W=np.column_stack(act)
        B=np.diag(np.r_[d.err.values**2,er[j]**2])
        B[:n,:n]+=X@X.T;B[n:,n:]+=W@W.T
        self.B=B
        self.Y=np.asfortranarray(np.column_stack([self.obs]+[np.r_[rvwave(t,*self.fram[k]),np.zeros(m)] for k in ['s','L']]))
        self.bias=np.array([0.,4.,1.,5.])
        self.ih=[0,1,2,3,7,8,9,10]+([] if self.pure else [4,6])+([] if self.fixed else [5])
        self.nd=len(self.ih)
    def scales(self,v):
        # Work in log positive scales except the two signed responses and Prot.
        y=np.array([0.,0.,0.,0.,np.log(40.),self.fram['L'][0],0.,0.,0.,0.,0.])
        y[self.ih]=v
        if np.any(abs(y[[0,1,7,8,9,10]])>12.) or abs(y[2])+abs(y[3])>35.:return -np.inf,None
        tmin,tmax=(100.,1600.) if self.long else (7.,400.)
        if not np.log(tmin)<y[4]<np.log(tmax) and not self.pure:return -np.inf,None
        if not np.log(.3)<y[6]<np.log(6.) or not 10.<y[5]<65.:return -np.inf,None
        z=y.copy();i=[0,1,4,6,7,8,9,10];z[i]=np.exp(y[i])
        prior=y[[0,1,7,8,9,10]].sum()-.5*((z[2]/2.)**2+(z[3]/2.)**2+((z[5]-33.)/9.)**2)
        for k in [0,1]:prior-=.5*(z[k]/3.)**2
        for k in [7,8,9,10]:prior-=.5*(z[k]/1.5)**2
        return prior,z
    def kernel(self,z):
        jk,jv,a,b,tau,p,g,s1,s2,u1,u2=z
        # Q(t,s) = exp(−dt²/2τ² − γ sin²(π dt/P)).
        om=2.*np.pi/p
        co=np.cos(self.dt*om)
        si=np.sin(self.dt*om)
        if self.pure:
            k=co;dx=-si;dd=co
        else:
            it=tau**-2;u=.5*g*om
            k=np.exp((-.5*it)*self.dt2+(.5*g)*(co-1.))
            d=-it*self.dt-u*si
            norm=it+u*om
            dx=k*d/np.sqrt(norm)
            dd=k*(it+u*om*co-d*d)/norm
        C=self.B.copy()
        j=self.idx;n=self.n
        scale=np.where(self.ind,s2,s1)
        C[:n,:n]+=a*a*k+b*b*dd
        if 'independent' not in self.opt:
            C[:n,n:]+=(a*k[:,j]+b*dx[:,j])*scale
            C[n:,:n]=C[:n,n:].T
        C[n:,n:]+=k[self.ii]*scale[None,:]*scale[:,None]
        C[self.diag]+=np.concatenate([np.where(self.i,jv*jv,jk*jk),np.where(self.ind,u2*u2,u1*u1)])
        return C.T
    def density(self,v,full=False):
        p,z=self.scales(v)
        if not np.isfinite(p):return -np.inf,np.zeros(8)
        C=self.kernel(z)
        L,info=dpotrf(C,lower=1,overwrite_a=1,clean=0)
        if info:return -np.inf,np.zeros(8)
        U,info=dtrtrs(L,self.Y,lower=1)
        if info:raise ValueError(info)
        G=U.T@U
        y2,ys,yl=G[0];ss,sl=G[1,1:];ll=G[2,2]
        q=-np.log(L.diagonal()).sum()-.5*y2
        vs=1./(ss+.04)
        zs=.5*(ys**2*vs+np.log(.04*vs))
        v0=1./(ll+.04);m0=yl*v0
        v1=1./(ll+.04-sl**2*vs);m1=(yl-sl*ys*vs)*v1
        vals=np.array([0.,.5*(m0**2/v0+np.log(.04*v0)),zs,zs+.5*(m1**2/v1+np.log(.04*v1))])
        c=vals-self.bias;top=c.max();mix=top+np.log(np.exp(c-top).sum())
        parts=np.array([*(vals-mix),m0,np.sqrt(v0),m1,np.sqrt(v1)])
        return p+q+mix,parts
    def init(self,rng,walk):
        vals=[]
        for i in range(walk):
            t=rng.uniform(120.,1450.) if self.long else rng.uniform(14.,110.)
            x=np.array([np.log(1.85),np.log(1.2),.2,.2,np.log(t),rng.uniform(21.,47.),rng.uniform(-.8,1.4),
                       np.log(.44),np.log(.50),np.log(.8),np.log(.7)])
            s=x+rng.normal(size=len(x))*np.array([.2,.2,1.5,1.5,0.,0.,0.,.9,.9,.7,.7])
            vals.append(s[self.ih])
        return np.stack(vals)
    def verify(self,v):
        p,z=self.scales(v)
        C=self.kernel(z)
        y=self.obs
        h,part=self.density(v)
        if not self.pure:
            a,b,tau,P,g=z[2:7]
            taui=1./tau**2
            def q(t):return np.exp(-.5*t**2*taui-g*np.sin(np.pi*t/P)**2)
            u=.001
            d=1./(taui+2*g*(np.pi/P)**2)
            k=q(self.dt)
            dx=(q(self.dt+u)-q(self.dt-u))/(2.*u)*np.sqrt(d)
            dd=(2*k-q(self.dt+u)-q(self.dt-u))/u**2*d
            j=self.idx
            m=C[:self.n,:self.n]-self.B[:self.n,:self.n]-(a*a*k+b*b*dd)
            if 'independent' not in self.opt:
                t=(a*k+b*dx)[:,j]*np.where(self.ind,z[8],z[7])
                np.testing.assert_allclose(C[:self.n,self.n:],t,atol=.00003)
            np.fill_diagonal(m,0.)
            assert abs(m).max()<.0003
        ls=[]
        for i in range(4):
            M=C.copy()
            if i>=2:M+=25.*np.outer(self.Y[:,1],self.Y[:,1])
            if i%2==1:M+=25.*np.outer(self.Y[:,2],self.Y[:,2])
            L=np.linalg.cholesky(M)
            w=np.linalg.solve(L,y)
            ls.append(-np.log(np.diag(L)).sum()-.5*w@w)
        np.testing.assert_allclose(np.array(ls)-ls[0],part[:4]-part[0],atol=.00001)
        np.testing.assert_allclose(h,p+logsumexp(np.array(ls)-self.bias),atol=.00001)
    def ensemble(self,seed,walk,steps,burn):
        np.random.seed(seed)
        rng=np.random.default_rng(seed)
        v=self.init(rng,walk)
        self.verify(v[0])
        sm=emcee.EnsembleSampler(walk,self.nd,self.density,moves=[(emcee.moves.StretchMove(a=1.8),.7),(emcee.moves.DEMove(),.3)])
        sm.run_mcmc(v,steps,progress=False)
        chain=sm.get_chain(discard=burn)
        tau=sm.get_autocorr_time(discard=burn,tol=0)
        v=chain[1::2].reshape(-1,self.nd)
        pars=np.repeat(np.array([[1.,1.,0.,0.,40.,self.fram['L'][0],1.,1.,1.,1.,1.]]),len(v),axis=0)
        for j,k in enumerate(self.ih):
            pars[:,k]=v[:,j] if k in [2,3,5] else np.exp(v[:,j])
        cols=['bc','bcL','bcs','bcsL','mu','sd','mu_s','sd_s']
        part=sm.get_blobs(discard=burn)[1::2].reshape(-1,8)
        rec=pd.DataFrame(np.c_[pars,part],columns=param_names+cols)
        diag=dict(seed=seed,steps=steps,walkers=walk,burn=burn,accept=sm.acceptance_fraction.mean(),maxtau=tau.max())
        diag.update({'tau_'+param_names[k]:tau[j] for j,k in enumerate(self.ih)})
        return rec,diag
def dist(rec,short,fast=False):
    base='bcs' if short else 'bc'
    mu=rec['mu_s' if short else 'mu'].values;sd=rec['sd_s' if short else 'sd'].values
    ll0=rec[base].values;ll=rec[base+'L'].values
    w=softmax(ll)
    stats=dict(logBF=Zmix(ll)-Zmix(ll0),logBFpos=Zmix(ll+np.log(2.)+log_ndtr(mu/sd))-Zmix(ll0),
               neg=w@ndtr(-mu/sd),meanK=w@mu,scale=np.sqrt(w@(sd*sd+mu*mu)-(w@mu)**2))
    if not fast:
        c=mixture_quantiles(mu,sd,w)
        stats.update(qlo=c[0],K=c[2],mlo=c[2]-c[1],mhi=c[3]-c[2],qhi=c[4])
        for k in param_names:
            u,v,r=weighted(rec[k].values,w)
            stats.update({k:v,'lo_'+k:u,'hi_'+k:r})
    return stats
def run(name,seed,walk,steps,burn,reps):
    start=time.monotonic()
    g=Joint(name)
    print('starting',name,g.n,g.m,g.nd,flush=True)
    repsd=[];diags=[]
    for i in range(reps):
        t0=time.time()
        rec,di=g.ensemble(seed+i,walk,steps,burn)
        q=dist(rec,False,True);r=dist(rec,True,True)
        di.update(q);di.update({'short_'+k:v for k,v in r.items()})
        diags.append(di)
        repsd.append(rec)
        print(name,'ensemble',i,'sec',round(time.time()-t0,2),'accept',round(di['accept'],3),'tau',round(di['maxtau'],2),'mean',round(q['meanK'],4),'lnB+',round(q['logBFpos'],4),'with s',round(r['logBFpos'],4),flush=True)
    dh=pd.DataFrame(diags)
    dh.to_csv(J/f'{name}_diag.csv',index=False)
    overall=pd.concat(repsd,ignore_index=True)
    out=[]
    ratio=[]
    for col in [param_names[k] for k in g.ih]+['mu','bc','bcL']:
        arr=np.stack([r[col].values for r in repsd])
        if len(arr[0])%2:arr=arr[:,:-1]
        if arr.std()>1.e-9:ratio.append((col,rank_rhat(arr.reshape(2*reps,-1))))
    pd.DataFrame(ratio,columns=['name','rank_split']).to_csv(J/f'{name}_convergence.csv',index=False)
    for sh in [False,True]:
        label='bcs' if sh else 'bc'
        summary=dist(overall,sh)
        x='short_' if sh else ''
        out.append(dict(name=name,base=label,nind=g.m,nrv=g.n,rankmax=max([x[1] for x in ratio]),seK=dh[x+'meanK'].std()/np.sqrt(reps),
                         seBF=dh[x+'logBFpos'].std()/np.sqrt(reps),duration=time.monotonic()-start,**summary))
    # Deterministic thinning of equal-mixture posterior, log importance weights retained.
    overall.iloc[::7].to_parquet(J/f'{name}_posterior.parquet',index=False)
    z=pd.DataFrame(out)
    z.to_csv(J/f'{name}_stats.csv',index=False)
    print(z[['name','base','K','mlo','mhi','logBFpos','seBF','rankmax','tau','prot']].round(4).to_string(index=False),flush=True)
def summary():
    z=pd.concat([pd.read_csv(f) for f in sorted(J.glob('*_stats.csv')) if not f.stem.endswith('demo_stats')],ignore_index=True)
    z.to_csv(OUT/'joint_activity.csv',index=False)
    return z
if __name__=='__main__':
    for x in sys.argv[1:]:
        name,*args=x.split(':')
        run(name,*map(int,args))
    if any(not x.split(':')[0].endswith('demo') for x in sys.argv[1:]) or len(sys.argv)==1:summary()
