"""Keplerian robustness tests at the photometric periods including correlated noise.
All primary amplitudes and offsets have the prior widths in hip_rv_bayes.
Eccentricities conditioned on the transits use Rayleigh distributions truncated at
0.30 and random pericentres as sensitivity checks. This does not enforce dynamical
stability or count evidence for the eccentricities from the transit shapes.
"""
from hip_rv_bayes import *
from hip_specvel import DV
DE=OUT/'rv_ecc'
DE.mkdir(exist_ok=True)
BEST={'b':(10.751142502805827,1393.0800519352908),'c':(19.605170205533565,1398.3008378297534),
      's':(5.839276969014079,1387.2576012617792),'L':(40.75339437134673,4275.914252778711)}
def waves(t,period,epoch,e,omega):
    # Rows are different draws at fixed times. Exact solution of Kepler's equation.
    phase=(t[None,:]-np.asarray(epoch).reshape(-1,1))*(2.*np.pi/np.asarray(period).reshape(-1,1))
    w=omega[:,None];e=e[:,None]
    nu=np.pi/2.-w
    E0=2.*np.arctan2(np.sqrt(1-e)*np.sin(nu/2),np.sqrt(1+e)*np.cos(nu/2))
    M=(phase+E0-e*np.sin(E0)+np.pi)%(2*np.pi)-np.pi
    E=M+.85*e*np.sign(np.sin(M))
    for j in range(6):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-M))<1.e-11
    x=np.cos(E)
    return ((x-e)*np.cos(w)-np.sqrt(1.-e*e)*np.sin(E)*np.sin(w))/(1.-e*x)+e*np.cos(w)
def upd(g,i,s=5.):
    v=1./(g[i,i]+s**-2);mu=g[i,0]*v
    val=.5*(g[0,i]*mu+np.log(v/s**2))
    return g-np.outer(g[:,i],g[i,:])*v,val,mu,np.sqrt(v)
def logz(C,obs):
    ev=np.linalg.eigvalsh(C)
    assert ev.min()>0
    ld=np.log(ev).sum()
    return -.5*(ld+obs@np.linalg.solve(C,obs)+len(obs)*np.log(2.*np.pi))
class EccModel(Model):
    def __init__(self,name,sigma):
        super().__init__(name)
        a=density(data('tell' in name.split('_')[1:]),name)
        self.dataset=a.copy()
        self.t=self.t.copy();self.y=self.y.copy();self.dv=self.dv.copy()
        self.sigma=sigma
        self.id=f'{name}_{round(sigma*1.e3):03d}'
        for k in ('b','c'):
            x=rvwave(self.t,*self.frame[k])
            self.C0-=25.*np.outer(x,x)
        self.frame=BEST
        tab=pd.read_csv(DV/'spec_vel.csv')
        sub=self.I==1
        if sub.any():
            idx=np.argmin(abs(self.t[sub,None]-tab.dace_t.values[None,:]),axis=1)
            assert max(abs(tab.dace_t.values[idx]-self.t[sub]))<1.e-6
            for method in ['primary','ccf','optical','blue','green','red']:
                if method in name.split('_')[1:]:
                    y=tab[method].values[idx]
                    self.y[sub]=y-np.median(y)
                    old=self.dv.copy()
                    self.dv[sub]=tab[method+'_err'].values[idx]**2
                    self.C0[self.idx]+=self.dv-old
                    self.t[sub]=tab.t.values[idx]
                    self.dt=self.t[:,None]-self.t[None,:];self.dt2=self.dt**2
            if 'unit' in name.split('_')[1:]:
                u=tab.unit.values[idx]
                for code in np.unique(u):
                    b=np.zeros(self.n);b[sub]=u==code
                    self.C0+=4.0*np.outer(b,b)
        self.errors='ephem' in name.split('_')
        if self.errors:
            from hip_chain import load
            r=load('hybrid_gp_high')[['p','t0']].to_numpy()
            self.ephem=r[np.random.default_rng(84509).permutation(len(r))]
    def sample(self,u):
        a=self.prior(u[:,:self.dim])
        q=u[:,self.dim:]
        if self.sigma==0.:e=np.zeros_like(q[:,:4])
        else:
            c=-np.expm1(-.5*(.30/self.sigma)**2)
            e=self.sigma*np.sqrt(-2.*np.log1p(-c*q[:,:4]))
        w=q[:,4:8]*2.*np.pi
        p=np.tile(np.array([self.frame[k] for k in 'bcsL'])[None,:,:],(len(u),1,1))
        if self.errors:
            p[:,3,:]=self.ephem[(q[:,8]*len(self.ephem)).astype(int)]
            dev=ndtri(fold_safe(q[:,9:15])).reshape(len(u),3,2)
            # Independent perturbations at the central data epoch and in slopes.
            # Conservative scale check, no claim of covariance precision for b/c/s.
            p[:,:3,0]+=dev[:,:,0]*np.array([2.e-5,4.e-5,1.5e-5])
            p[:,:3,1]+=dev[:,:,1]*np.array([.004,.007,.005])+(np.array([self.frame[k][0] for k in 'bcs'])-p[:,:3,0])*np.array([110.,62.,205.])
        return a,e,w,p
    def subset(self,a,e,w,p):
        Ys=np.empty((len(e),self.n,5))
        Ys[:,:,0]=self.y[None,:]
        for i in range(4):
            Ys[:,:,i+1]=waves(self.t,p[:,i,0],p[:,i,1],e[:,i],w[:,i])
            if max(abs(rvwave(self.t,*p[0,i],e[0,i],w[0,i])-Ys[0,:,i+1]))>1.e-7:raise ValueError('orbit verification')
        return Ys
    def solve(self,z,Y,check=False):
        C=self.kernel(z)
        if check:test=C.copy()
        L,info=dpotrf(C,lower=1,overwrite_a=1,clean=0)
        if info:raise ValueError(info)
        V,info=dtrtrs(L,Y,lower=1,overwrite_b=0)
        if info:raise ValueError(info)
        H=V.T@V
        base=self.const-np.log(L.diagonal()).sum()-.5*H[0,0]
        for i in (1,2):
            H,change,_,_=upd(H,i)
            base+=change
        H1,ds,ms,ss=upd(H,3)
        answers=[]
        for j,(g,ll) in enumerate(((H,base),(H1,base+ds))):
            Z,v,m,s=upd(g,4)
            answers.extend((ll,m,s))
            if check:
                prior=Y[:,1:3+j]*5.
                B=test+prior@prior.T
                assert abs(logz(B,self.y)-ll)<1.e-5
                assert abs(logz(B+25.*np.outer(Y[:,4],Y[:,4]),self.y)-ll-v)<1.e-5
        return answers
    def fit(self,power,reps,seed):
        t=time.monotonic()
        measures=[];state=[]
        for j in range(reps):
            u=qmc.Sobol(self.dim+(15 if self.errors else 8),scramble=True,seed=seed+j).random_base2(power)
            z,e,w,p=self.sample(u);outputs=[]
            for i in range(0,len(z),1024):
                cut=slice(i,i+1024)
                Y=self.subset(z[cut],e[cut],w[cut],p[cut])
                outputs.extend(self.solve(a,v,check=(i==0 and l==0)) for l,(a,v) in enumerate(zip(z[cut],Y)))
            measures.append(np.array(outputs))
            state.append(np.c_[z,e,w,p[:,3,:]])
            v=measures[-1]
            print(self.id,j,'sec',round(time.monotonic()-t,2),'logZ',np.round([Zmix(v[:,0]),Zmix(v[:,3])],3),flush=True)
        m=np.vstack(measures);x=np.vstack(state)
        rows=[]
        for j,base in enumerate(['bc','bcs']):
            n,mu,std=m[:,3*j:3*j+3].T
            k=n+.5*(mu/std)**2+np.log(std/5.)
            kp=k+np.log(2.)+log_ndtr(mu/std)
            w=softmax(k);w0=softmax(n)
            vals=mixture_quantiles(mu,std,w);prob=np.sum(w*ndtr(-mu/std))
            logs=Zmix(kp)-Zmix(n)
            spread=np.array([Zmix(b)-Zmix(a) for a,b in zip(np.split(n,reps),np.split(kp,reps))])
            row=dict(test=self.name,base=base,sigma=self.sigma,N=self.n,seed=seed,power=power,reps=reps,
                     ESS0=1./np.sum(w0*w0),ESS1=1./np.sum(w*w),maxw=w.max(),lnZ0=Zmix(n),lnZ=Zmix(k),logBF=Zmix(k)-Zmix(n),
                     logBFpos=logs,seBF=spread.std(ddof=1)/np.sqrt(reps),neg=prob,sig=stats.norm.isf(prob),
                     K=vals[2],mlo=vals[2]-vals[1],mhi=vals[3]-vals[2],qlo=vals[0],qhi=vals[4])
            names=['jK','jV','amp','tau','P','gamma','ratio','eb','ec','es','eL','wb','wc','ws','wL','Porb','epoch']
            for name in ('eb','ec','eL','amp','P'):
                lo,med,hi=weighted(x[:,names.index(name)],w);row.update({name:med,'lo_'+name:lo,'hi_'+name:hi})
            rows.append(row)
            rng=np.random.default_rng(seed+2000+71*j)
            idx=rng.choice(len(w),size=16000,replace=True,p=w)
            D=pd.DataFrame(x[idx],columns=names)
            D['mu']=mu[idx];D['sd']=std[idx];D['K']=rng.normal(mu[idx],std[idx])
            D.to_parquet(DE/f'{self.id}_{base}.parquet',index=False)
        a=pd.DataFrame(rows);a.to_csv(DE/f'{self.id}.csv',index=False)
        print(a[['test','base','K','mlo','mhi','sig','logBFpos','seBF','eL','ESS0','ESS1']].round(4).to_string(index=False),flush=True)
def collect():
    a=pd.concat([pd.read_csv(f) for f in sorted(DE.glob('*.csv'))],ignore_index=True)
    a.to_csv(OUT/'rv_ecc.csv',index=False)
    print(a[a.base=='bc'][['test','sigma','K','mlo','mhi','logBFpos','seBF']].round(3).to_string(index=False))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        name,sig,power,reps,seed=arg.split(':')
        EccModel(name,float(sig)).fit(int(power),int(reps),int(seed))
    collect()

