"""Analytic marginal likelihood for the transit-conditioned velocity test with randomized Sobol integration.
Combine linear signals and zero points as low rank covariances. Assess L with and
without the short-period signal. No prior from the inferred planet radius is used.
"""
from hip_rv import *
from scipy.special import ndtr,ndtri,logsumexp,softmax,log_ndtr
from scipy.linalg.lapack import dpotrf,dtrtrs
from scipy.stats import qmc
from scipy.optimize import brentq
import time
DST=OUT/'rv_bayes'
DST.mkdir(parents=True,exist_ok=True)
def fold_safe(x):return np.clip(x,1.e-12,1.-1.e-12)
def hn(x,scale):return ndtri(.5+.5*fold_safe(x))*scale
def trunc(x,center,width,low,high):
    a=ndtr((low-center)/width);b=ndtr((high-center)/width)
    return center+width*ndtri(a+fold_safe(x)*(b-a))
def lu(x,a,b):return np.exp(np.log(a)+x*np.log(b/a))
def weighted(u,w,q=(.16,.5,.84)):
    ix=np.argsort(u)
    return np.interp(q,np.cumsum(w[ix])-.5*w[ix],u[ix])
def Zmix(x):
    return logsumexp(x)-np.log(len(x))
def mixture_quantiles(mu,sd,w):
    # CDF quantiles of the marginalized signed-amplitude posterior, exact given the quadrature.
    good=w>1.e-14;mu=mu[good];sd=sd[good];wt=w[good]/w[good].sum()
    def q(x):return np.sum(wt*ndtr((x-mu)/sd))
    return np.array([brentq(lambda x:q(x)-p,-30.,30.) for p in [.025,.16,.5,.84,.975]])
def density(a,name):
    key=name.split('_')[0]
    if 'Konly' in name.split('_')[1:]:a=a[a.inst=='HIRES'].reset_index(drop=True)
    if 'Vonly' in name.split('_')[1:]:a=a[a.inst=='ESPRESSO'].reset_index(drop=True)
    if 'out' in name.split('_')[1:]:
        from hip_rv_scan import observations
        o=observations(a)
        a=a[~a.t.isin(o[o.inside].t)].reset_index(drop=True)
    if 'late' in name.split('_')[1:]:a=a[a.t>=2300].reset_index(drop=True)
    if 'early' in name.split('_')[1:]:a=a[a.t<2300].reset_index(drop=True)
    return a
class Model:
    def __init__(self,name):
        self.name=name
        self.key=name.split('_')[0]
        a=density(data('tell' in name.split('_')[1:]),name)
        self.n=len(a)
        self.frame=ORIG if 'orig' in name else FR
        self.t=t=a.t.values
        self.y=y=a.y.values
        self.I=I=a.I.values
        self.dv=a.err.values**2
        self.dt=t[:,None]-t[None,:]
        self.dt2=self.dt**2
        self.eq=I[:,None]==I[None,:]
        self.idx=np.diag_indices(len(a))
        self.j0=3.
        self.k0=5.
        if 'narrow' in name.split('_')[1:]:self.k0=2.
        if 'broad' in name.split('_')[1:]:self.k0=10.
        extra=[];sigma=[]
        if 'act' in name.split('_')[1:]:extra+=['shk','ha','bis','fwhm']
        if 'shk20' in name.split('_')[1:]:extra+=['shk20','ha','bis','fwhm']
        if 'season' in name.split('_')[1:]:extra+=['seasons']
        if 'yearly' in name.split('_')[1:]:extra+=['P365.25','P182.625','P121.75']
        if '26d' in name.split('_')[1:]:extra+=['P26.06']
        if '122d' in name.split('_')[1:]:extra+=['P122.0']
        if 'linE' in name.split('_')[1:]:extra+=['eb','ec']
        x,n=build(a,'bc',extra,self.frame)
        for k in n:
            if k in ['HIRES','ESPRESSO']:sigma.append(50.)
            elif k in ('b','c'):sigma.append(5.)
            elif k[0] in 'KV':sigma.append(2.)
            elif k.startswith(('sinP','cosP')):sigma.append(2.)
            elif k.startswith(('eb','ec')):sigma.append(.30)
            else:sigma.append(1.2)
        z=x*np.array(sigma)
        self.C0=z@z.T
        self.C0[self.idx]+=self.dv
        self.Y=np.asfortranarray(np.column_stack([y,rvwave(t,*self.frame['s']),rvwave(t,*self.frame['L'])]))
        self.const=-.5*self.n*np.log(2.*np.pi)
        self.dim={'white':2,'gp':6,'gpind':6,'matern':4,'coherent':3,'longrot':5,'exactrot':5,'freeqp':6,'different':7,'periodic':4,'sho':5,'gplocal':6}[self.key]
    def prior(self,u):
        n=len(u)
        z=np.zeros((n,7));key=self.key
        z[:,:2]=hn(u[:,:2],3.)
        z[:,3]=1.;z[:,4]=33.;z[:,5]=1.;z[:,6]=1.
        if key=='white':return z
        z[:,2]=hn(u[:,2],3.)
        if key=='coherent':
            z[:,4]=self.frame['L'][0]
            return z
        if key=='periodic':
            z[:,4]=trunc(u[:,3],33.,9.,10.,65.);return z
        z[:,3]=lu(u[:,3],7.,400.)
        if key=='matern':return z
        if key=='exactrot':
            z[:,4]=self.frame['L'][0];z[:,5]=lu(u[:,4],.3,6.)
        elif key=='longrot':
            z[:,3]=lu(u[:,3],100.,1600.)
            z[:,4]=self.frame['L'][0];z[:,5]=lu(u[:,4],.3,6.)
        else:
            z[:,4]=trunc(u[:,4],33.,9.,10.,65.) if key!='freeqp' else 10.+55.*u[:,4]
            if self.dim>5:z[:,5]=lu(u[:,5],.3,6.)
        if key=='gplocal':z[:,3]=lu(u[:,3],7.,100.)
        if key=='different':z[:,6]=np.exp(.5*ndtri(fold_safe(u[:,6])))
        return z
    def kernel(self,z):
        jk,jv,amp,tau,per,gamma,ratio=z
        key=self.key
        if key=='white':C=np.array(self.C0,order='F',copy=True)
        else:
            if key in ('coherent','periodic'):r=np.cos((2.*np.pi/per)*self.dt)
            elif key=='sho':r=np.cos((2.*np.pi/per)*self.dt)*np.exp(-np.abs(self.dt)/tau)
            elif key=='matern':
                s=(np.sqrt(3.)/tau)*np.abs(self.dt)
                r=(1.+s)*np.exp(-s)
            else:
                r=np.sin((np.pi/per)*self.dt)
                r=np.exp((-0.5/tau**2)*self.dt2-gamma*r*r)
                if key=='gpind':r*=self.eq
                if key=='different':
                    b=np.where(self.I,ratio,1.)
                    r*=b[:,None]*b[None,:]
            C=(self.C0+r*(amp*amp)).T
        C[self.idx]+=np.where(self.I,jv*jv,jk*jk)
        return C
    def eval(self,z):
        C=self.kernel(z)
        L,info=dpotrf(C,lower=1,overwrite_a=1,clean=0)
        if info:raise ValueError(info)
        U,info=dtrtrs(L,self.Y,lower=1,overwrite_b=0)
        G=U.T@U
        y2,ys,yL=G[0]
        ss,sL=G[1,1:]
        LL=G[2,2]
        lbc=self.const-np.log(L.diagonal()).sum()-.5*y2
        # Posterior moments in the baseline with s, via Woodbury/Sherman-Morrison.
        vs=1./(ss+1./25.)
        lbcs=lbc+.5*(ys*ys*vs+np.log(vs/25.))
        v=1./(LL+self.k0**-2)
        v1=1./(LL+self.k0**-2-sL*sL*vs)
        return (lbc,yL*v,np.sqrt(v),lbcs,(yL-ys*vs*sL)*v1,np.sqrt(v1))
    def verify(self,z,v):
        # Independent dense likelihood check at one point per run, including the added K.
        C=self.kernel(z)
        for j in [0,1]:
            if j==1:C=C+25.*np.outer(self.Y[:,1],self.Y[:,1])
            ll,mean,sd=v[3*j:3*j+3]
            for add in [False,True]:
                A=C+(self.k0**2*np.outer(self.Y[:,2],self.Y[:,2]) if add else 0.)
                orig=self.const-.5*(np.log(np.linalg.eigvalsh(A)).sum()+self.y@np.linalg.solve(A,self.y))
                expected=ll+(.5*(mean/sd)**2+np.log(sd/self.k0) if add else 0.)
                assert abs(orig-expected)<1.e-5,(orig,expected)
    def integrate(self,power,reps,seed):
        t0=time.monotonic()
        draws=[];vals=[]
        for j in range(reps):
            d=self.prior(qmc.Sobol(d=self.dim,scramble=True,seed=seed+j).random_base2(power))
            v=np.array([self.eval(x) for x in d])
            self.verify(d[0],v[0])
            draws.append(d);vals.append(v)
            print(self.name,j,'time',round(time.monotonic()-t0,2),'logbase',np.round([Zmix(v[:,0]),Zmix(v[:,3])],3),flush=True)
        samples=np.vstack(draws);Y=np.vstack(vals)
        rows=[]
        for i,base in enumerate(['bc','bcs']):
            lk0,mu,sd=Y[:,3*i:3*i+3].T
            l1=lk0+np.log(sd/self.k0)+.5*(mu/sd)**2
            l1pos=l1+np.log(2.)+log_ndtr(mu/sd)
            w=softmax(l1);w0=softmax(lk0)
            stat=mixture_quantiles(mu,sd,w)
            neg=np.sum(w*ndtr(-mu/sd))
            d=np.array([Zmix(y)-Zmix(x) for x,y in zip(np.split(lk0,reps),np.split(l1pos,reps))])
            row=dict(test=self.name,base=base,n=self.n,seed=seed,power=power,reps=reps,ESS0=1./np.sum(w0**2),ESS1=1./np.sum(w**2),maxw=max(w),logZ0=Zmix(lk0),logZ1=Zmix(l1),logBF=Zmix(l1)-Zmix(lk0),logBFpos=Zmix(l1pos)-Zmix(lk0),seBF=np.std(d,ddof=1)/np.sqrt(reps),neg=neg,K=stat[2],mlo=stat[2]-stat[1],mhi=stat[3]-stat[2],qlo=stat[0],qhi=stat[4],sig=stats.norm.isf(neg))
            for label,s in zip(['jK','jV','amp','tau','P','gamma','ratio'],samples.T):
                lo,med,hi=weighted(s,w);row.update({label:med,'lo_'+label:lo,'hi_'+label:hi})
            rows.append(row)
            rg=np.random.default_rng(seed+3711+91*i)
            k=rg.choice(len(w),size=30000,replace=True,p=w)
            q=pd.DataFrame(samples[k],columns=['jK','jV','amp','tau','P','gamma','ratio'])
            q['mean']=mu[k];q['sd']=sd[k];q['K']=rg.normal(mu[k],sd[k])
            q.to_parquet(DST/f'{self.name}_{base}.parquet',index=False)
        df=pd.DataFrame(rows)
        df.to_csv(DST/(self.name+'.csv'),index=False)
        print(df[['test','base','K','mlo','mhi','sig','logBFpos','seBF','ESS0','ESS1','maxw','amp','tau','P']].round(4).to_string(index=False),flush=True)
def summary():
    w=pd.concat([pd.read_csv(x) for x in sorted(DST.glob('*.csv'))],ignore_index=True)
    w.to_csv(OUT/'rv_bayes.csv',index=False)
    print(w[w.base=='bc'][['test','n','K','mlo','mhi','sig','logBFpos','seBF','ESS0','ESS1','amp','tau','P']].round(3).to_string(index=False))
if __name__=='__main__':
    if sys.argv[1]=='summary':summary()
    else:
        for j,key in enumerate(sys.argv[4:]):Model(key).integrate(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])+400*j)
