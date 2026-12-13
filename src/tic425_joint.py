"""Simultaneous, three-clock TESS model. No detections are treated as known planets.

Conditional likelihood with pre-estimated whole-sector Gaussian process.
Use the inverse covariance projected off orbit offsets and the original
photometric measurements (without subtracting previous planet fits). For
speed restrict the model support and compute an exact sufficient statistic
for this time support. Tests compare to a direct evaluation.
"""
from tic425_activity import *
from hip_visit_kernel import kernel as fastkepler,dbl
from hip_host_evidence import AR,RE
from hip_chain import rhat
import batman,math,time,emcee
from scipy.linalg import block_diag
from scipy.interpolate import RegularGridInterpolator
from astropy.constants import R_sun,au
from math import pi,exp,sin,sqrt,log,cos,asin,isfinite
from functools import lru_cache
JT=HOME/'joint';JT.mkdir(exist_ok=True)
NM=['outer','catalog','inner']
def limb():
    f=next(Path('.validation/lib').glob('python*/site-packages/triceratops/data/ldc_tess.csv'))
    a=pd.read_csv(f);a=a[(a.Teff.between(4750,5000))&(a.logg.between(4.5,5.))&(a.Z.abs()<.11)&(a.xi==2.)]
    vals=a.sort_values(['Teff','logg','Z'])[['aLSM','bLSM']].to_numpy().reshape(2,2,3,2)
    return RegularGridInterpolator(([4750,5000],[4.5,5],[-.1,0.,.1]),vals)([[4840.,4.60,-.03]])[0]
@lru_cache(48)
def observed(s,src,nb,kind,condition):
    d=series(s,src,nb)
    # Recover exactly the original flux before division by earlier-clock
    # predictions. This reproduces the blind grouping and isolated-spike cut.
    v,y=residual(T,s,src)
    q=v.ok.copy()
    f=1.e6*(y[q]/np.median(y[q])-1.)/v.fac
    t=v.t[q]
    e=1.e6*v.e[q]/v.y[q]/v.fac
    if not .3*d.wn<np.median(e)<2*d.wn:e=np.full_like(t,d.wn)
    df=f-median_filter(f,size=5,mode='nearest')
    good=abs(df)<8*d.wn
    ii=np.flatnonzero(q)[good]//d.nb
    w=e[good]**-2
    den=np.bincount(ii,weights=w)
    keep=np.bincount(ii)>=max(1,d.nb//2)
    mean=lambda z:np.bincount(ii,weights=z[good]*w)[keep]/den[keep]
    gt=mean(t);i=np.searchsorted(gt,d.t)
    np.testing.assert_array_equal(gt[i],d.t)
    # Divide by the median, and by CROWDSAP only for simple apertures.
    yy=1.e6*(mean(v.y[q])[i]/np.median(v.y[q])-1.)/v.fac
    # Verify that the recovered series contains both earlier signals.
    np.testing.assert_allclose(mean(y[q])[i],d.raw,rtol=1.e-10)
    z=fit(s,src,kind,condition,nb)['theta']
    gp=GaussianProcess(kernel(z,kind));gp.compute(d.tx,diag=(np.exp(z[-1])*d.err)**2)
    U=gp.apply_inverse(d.X);V=np.linalg.inv(d.X.T@U)
    def apply(a):return gp.apply_inverse(a)-U@(V@(U.T@a))
    return SimpleNamespace(y=yy,t=d.t,exp=d.dt,s=s,apply=apply,gp=gp,raw=d)
class Wave:
    def __init__(self,t,dt,idx,m,ns):
        self.m=m
        self.cy=dbl(np.rint((t-m.epoch)/m.period));self.time=dbl(t-m.epoch-self.cy*m.period)
        self.ex=dbl(dt);self.idx=idx;self.ns=ns
        self.z=dbl(np.zeros(len(t)*ns));self.ix=np.empty(len(t),'i4')
        self.trace=fastkepler().trace
        self.p=(len(t),self.time.ctypes.data,self.cy.ctypes.data,self.ex.ctypes.data)
        self.q=(ns,self.ix.ctypes.data,self.z.ctypes.data)
    def add(self,g,e0,p,k,b,a,e,w,u,v):
        n=self.trace(*self.p,e0-self.m.epoch,p-self.m.period,p,a,k,b,e,w,*self.q)
        if n<0:raise ArithmeticError
        if n:
            model=batman._quadratic_ld._quadratic_ld(self.z[:n*self.ns],k,u,v,1)
            g[self.idx[self.ix[:n]]]+=(1.-model.reshape(-1,self.ns).mean(1))*1.e6
class Fold:
    def __init__(self,src='pdc',kind='rot',mode='multi',nb=6,subset='all',condition=False,ns=7):
        self.m=models();self.mode=mode;self.src=src;self.kind=kind;self.nb=nb
        self.subset=subset;self.condition=condition
        self.us=[];prec=[];y=[];sector=[];t=[];ex=[]
        for s in sorted(SALL):
            if s==13 and 'train'in subset:continue
            if s==94 and 'omit94'in subset:continue
            z=observed(s,src,nb,kind,condition)
            use=np.zeros(len(z.t),bool)
            for b in self.m:use|=abs(delta(z.t,b.period,b.epoch))<1.48*b.days+z.exp
            i=np.flatnonzero(use)
            Y=np.zeros((len(z.t),len(i)));Y[i,np.arange(len(i))]=1.
            P=z.apply(Y)[i,:]
            assert np.allclose(P,P.T,atol=1.e-16)
            prec.append(np.copy(P));y.append(z.apply(z.y)[i]);self.us.append((z,i))
            sector.extend([s]*len(i));t.extend(z.t[i]);ex.extend([z.exp]*len(i))
        self.y=np.hstack(y)
        self.t=np.array(t);self.s=np.array(sector);self.ex=np.array(ex)
        self.qlp=self.s==13
        self.waves=[];self.lo=[];self.hi=[]
        self.pieces=[];start=0
        for p in prec:
            self.pieces.append((slice(start,start+len(p)),p));start+=len(p)
        self.ld=limb()
        self.star0=[.77,.729818,.0878433,.0520703] if 'gaia'not in subset else [.79,.730,.048,.034]
        self.names=['mstar','rstar','u','v']+(['log_f13'] if self.qlp.any() else [])
        self.offset=len(self.names)
        for j,b in enumerate(self.m):
            mask=abs(delta(self.t,b.period,b.epoch))<1.48*b.days+self.ex
            cy=np.rint((self.t[mask]-b.epoch)/b.period)
            self.lo.append(cy.min());self.hi.append(cy.max())
            for long in [False,True]:
                jj=np.flatnonzero(mask&(self.qlp==long))
                if len(jj):self.waves.append((j,Wave(self.t[jj],self.ex[jj],jj,b,23 if long else ns)))
            self.names +=[k+str(j)for k in (['left','right','k','eta']+({'circ':[],'free':['days'],'multi':['ecos','esin'],'broad':['ecos','esin']}[mode]))]
        self.ndim=len(self.names)
        self.length=(self.ndim-self.offset)//3
    def state(self,z):
        mass,r,u,v=z[:4];M,R,sm,sr=self.star0
        if mass<.35 or mass>1.25 or r<.3 or r>1.3 or min(u,u+2*v,1-u-v)<=0:return None
        lp=-.5*(((mass-M)/sm)**2+((r-R)/sr)**2+((u-self.ld[0])/.08)**2+((v-self.ld[1])/.08)**2)
        if self.offset==5:
            if abs(z[4])>.9:return None
            lp-=.5*(z[4]/.21)**2
        par=[]
        for j in range(3):
            m=self.m[j];i=self.offset+j*self.length
            l,ri,k,eta=z[i:i+4]
            if max(abs(l),abs(ri))>.39*m.days or not (.001<k<.14 and 0.<eta<1.):return None
            b=(1.+k)*eta
            dp=(ri-l)/(self.hi[j]-self.lo[j])
            p=m.period+dp;epoch=m.epoch+l-self.lo[j]*dp
            a=AR*(mass*p*p)**(1/3)/r;e=0.;w=0.
            if self.mode=='free':
                days=z[i+4]
                if not .4*m.days<days<1.92*m.days:return None
                lp-=log(days/m.days)
                a=sqrt(b*b+((1.+k)**2-b*b)/(sin(pi*days/p)**2))
            elif self.mode in ['multi','broad']:
                ec,es=z[i+4:i+6];e=math.hypot(ec,es)
                if e>=.65 or a*(1.-e)<=1.+k:return None
                w=math.atan2(es,ec)
                # Isotropic bivariate Gaussian in eccentricity vector, with Rayleigh modulus.
                sc=.055 if self.mode=='multi'else .18
                lp+=-.5*(e/sc)**2+log((1.+es)/(1.-e**2))
            if a*(1-e)<=1+k:return None
            # Ensure the model is never truncated by the restricted support.
            t14=p/pi*asin(sqrt(max(0.,((1.+k)**2-b*b)/(a*a-b*b))))*sqrt(1.-e*e)/(1+e*sin(w))
            if .55*t14+max(abs(l),abs(ri))>1.45*m.days:return None
            par.append((epoch,p,k,b,a,e,w,u,v))
        return lp,par
    def model(self,z,par,which=None):
        g=np.zeros_like(self.y)
        for j,a in self.waves:
            if which is None or j in which:a.add(g,*par[j])
        if self.offset==5:g[self.qlp]*=exp(z[4])
        return g
    def linear(self,g):
        return -(self.y@g)-.5*sum(g[ii]@(p@g[ii]) for ii,p in self.pieces)
    def logp(self,z):
        a=self.state(z)
        if a is None:return -np.inf
        lp,par=a
        try:g=self.model(z,par)
        except ArithmeticError:return -np.inf
        ll=self.linear(g)
        return lp+ll if isfinite(ll)else -np.inf
    def check(self,z):
        a=self.state(z)
        if a is None:raise ValueError()
        lp,par=a;g=self.model(z,par)
        ll=0.;i0=0
        for u,i in self.us:
            b=u.y.copy();b[i]+=g[i0:i0+len(i)]
            ll+=.5*(u.y@u.apply(u.y)-b@u.apply(b))
            i0+=len(i)
        np.testing.assert_allclose(ll,self.linear(g),rtol=1.e-7,atol=1.e-6)
        if self.mode=='circ':
            v=np.zeros_like(self.y)
            for epoch,p,k,b,a,e,w,u1,u2 in par:
                times=delta(self.t,p,epoch)
                for width in np.unique(self.ex):
                    ix=(self.ex==width)&(abs(times)<p*.24)
                    v[ix]-=transit(times[ix],p,k,b,duration(p,k,b,a),u1,u2,width,23 if width>.012 else 7)
            if self.offset==5:v[self.qlp]*=exp(z[4])
            np.testing.assert_allclose(g,v,rtol=2.e-6,atol=.002)
    def init(self,n,rng):
        arr=[]
        while len(arr)<n:
            r=[rng.normal(self.star0[0],.032),rng.normal(self.star0[1],.024),rng.normal(self.ld[0],.04),rng.normal(self.ld[1],.04)]
            if self.offset==5:r+=[rng.normal(-.07,.102)]
            for m in self.m:
                r.extend([rng.normal(0,.034*m.days),rng.normal(0,.034*m.days),m.k*rng.normal(1.,.09),rng.uniform(.025,.77)])
                if self.mode=='free':r.extend([m.days*rng.normal(1.,.085)])
                if self.mode in ['multi','broad']:r.extend(rng.normal(0,.036,size=2))
            if self.state(np.array(r)) is not None:arr.append(r)
        return np.array(arr)
def sanity():
    for mode in ('circ','multi','free'):
        h=Fold(mode=mode)
        u=h.init(96,np.random.default_rng(124))
        for r in u[:8]:h.check(r)
        t=time.monotonic()
        l=[h.logp(r)for a in range(5)for r in u]
        print(mode,h.ndim,h.ld.round(4),h.lo,h.hi,len(h.t),[len(q)for _,q in h.pieces],np.max(l),'us',round(1.e6*(time.monotonic()-t)/len(l),1),flush=True)
if __name__=='__main__'and 'sanity'in sys.argv:sanity()

def summary_draws(h,b):
    d=pd.DataFrame(b,columns=h.names)
    d['rho_star']=d.mstar/d.rstar**3
    if 'log_f13'in d:d['s13_factor']=np.exp(d.log_f13)
    for j,m in enumerate(h.m):
        l=d['left'+str(j)];r=d['right'+str(j)]
        dp=(r-l)/(h.hi[j]-h.lo[j])
        p=m.period+dp;epoch=m.epoch+l-h.lo[j]*dp
        k=d['k'+str(j)];B=(1.+k)*d['eta'+str(j)]
        a=AR*(d.mstar*p*p)**(1/3)/d.rstar
        if h.mode=='free':
            a=np.sqrt(B*B+((1.+k)**2-B*B)/np.sin(pi*d['days'+str(j)]/p)**2)
        if h.mode in ['multi','broad']:
            x=d['ecos'+str(j)];y=d['esin'+str(j)]
        else:x=y=np.zeros(len(d))
        e=np.hypot(x,y);ci=B*(1.+y)/(a*(1.-e*e))
        # Duration formula is for reporting, not used to evaluate eccentric transits.
        factor=p/pi*24.*np.sqrt(1-e*e)/(1+y)
        D=factor*np.arcsin(np.clip(np.sqrt(((1.+k)**2-B*B)/(1.-ci*ci))/a,0.,1.))
        D2=factor*np.arcsin(np.clip(np.sqrt(np.maximum(0.,(1.-k)**2-B*B)/(1.-ci*ci))/a,0.,1.))
        depth=np.fromiter((1.e6*(1.-batman._quadratic_ld._quadratic_ld(np.array([q]),v,u,w,1)[0])for q,v,u,w in zip(B,k,d.u,d.v)),float,count=len(d))
        semimajor=AR*(p*p*d.mstar)**(1/3)*(R_sun/au).value
        for tag,z in dict(period=p,epoch=epoch,tref=epoch+p*int(np.rint(.5*(h.lo[j]+h.hi[j]))),b=B,depth=depth,
                          hours=D,ingress=30.*(D-D2),inclination=np.rad2deg(np.arccos(ci)),ecc=e,ars=a,au=semimajor,
                          radius=k*d.rstar/RE,rho_circ=(a/AR)**3/p**2 if h.mode=='free'else d.rho_star).items():d[tag+str(j)]=z
    return d
def single(tag,src,mode,subset,kind,nb,cond,seed,steps,burn,nwalk=72,thin=12):
    f=JT/f'{tag}_{seed}.parquet'
    if f.is_file():return
    h=Fold(src,kind,mode,nb,subset,bool(cond))
    assert nwalk>2*h.ndim
    print('start',tag,seed,len(h.t),h.ndim,h.ld,flush=True)
    r=np.random.default_rng(seed);np.random.seed(seed)
    pos=h.init(nwalk,r)
    h.check(pos[0])
    start=time.monotonic()
    sampler=emcee.EnsembleSampler(nwalk,h.ndim,h.logp,moves=[(emcee.moves.StretchMove(a=2.),.58),(emcee.moves.DEMove(),.42)])
    for k,step in enumerate(sampler.sample(pos,iterations=steps,progress=False)):
        if (k+1)%750==0:print(tag,seed,k+1,round(np.median(step.log_prob),2),round(sampler.acceptance_fraction.mean(),3),round(time.monotonic()-start,2),flush=True)
    z=sampler.get_chain(discard=burn,thin=thin,flat=True)
    a=summary_draws(h,z)
    a['logp']=sampler.get_log_prob(discard=burn,thin=thin,flat=True)
    a['seed']=seed;a['it']=np.arange(len(a))//nwalk;a['walker']=np.arange(len(a))%nwalk
    meta=dict(src=src,mode=mode,subset=subset,kind=kind,nb=nb,cond=cond,n=len(h.t),steps=steps,burn=burn,walkers=nwalk,thin=thin,seed=seed,
              lo=h.lo,hi=h.hi,ld=h.ld.tolist(),mass_rad=h.star0,accept=sampler.acceptance_fraction.mean(),mins=(time.monotonic()-start)/60.)
    f.with_suffix('.json').write_text(json.dumps(meta,indent=1))
    a.to_parquet(f.with_suffix('.tmp'),index=False);f.with_suffix('.tmp').replace(f)
    print('done',tag,seed,round(meta['mins'],2),a[['period0','epoch0','hours0','b0','radius0','depth0','rho_star']].median().round(6).to_dict(),flush=True)
def ensemble(tag):
    return pd.concat([pd.read_parquet(f)for f in sorted(JT.glob(tag+'_*.parquet'))if f.stem.rsplit('_',1)[0]==tag],ignore_index=True)
def overview():
    records=[]
    tags=sorted({f.stem.rsplit('_',1)[0] for f in JT.glob('*.parquet')})
    for tag in tags:
        x=ensemble(tag)
        n=x.seed.nunique()
        for col in x.columns:
            if col in ('seed','it','walker'):continue
            u=x[col].to_numpy()
            if np.ptp(u)==0:continue
            med,lo,hi,l2,h2=values(u)
            rh=rhat(u.reshape(2*n,-1)) if n>=2 else np.nan
            records.append(dict(tag=tag,n=n,name=col,mid=med,lower=lo,upper=hi,q025=l2,q975=h2,Rhat=rh))
    if records:
        a=pd.DataFrame(records);a.to_csv(JT/'summary.csv',index=False)
        print(a.pivot(index='tag',columns='name',values='mid')[['epoch0','period0','radius0','b0','hours0','depth0','rho_star']].round(6).to_string(),flush=True)
        print(a.groupby('tag').Rhat.max().round(5).to_string(),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='overview':overview();continue
        if arg=='sanity':continue
        tag,src,mode,subset,kind,nb,cond,start,n,steps,burn=arg.split(':')
        for i in range(int(n)):single(tag,src,mode,subset,kind,int(nb),int(cond),int(start)+i,int(steps),int(burn))
