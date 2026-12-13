"""Three-clock fit code extracted by src/tic425_release_fit.py.

The original camera data are rebinned and the full inverse-covariance
projection is rebuilt each time. Pre-estimated whole-sector noise parameters
are held fixed except when explicitly re-estimating them. The C++ kernel
evaluates the projected separations by solving Kepler's equation.
"""
from measure import *
from search import mad
from math import pi,exp,sin,sqrt,log,cos,asin,isfinite
from scipy.ndimage import median_filter
from scipy.optimize import minimize
from scipy.special import ndtri
from scipy.stats import rankdata
import ctypes as ct,os,subprocess,shutil,tempfile,math
from astropy.constants import R_earth,R_sun,GM_sun,au
HERE=None
AC=A/'noise'
SALL=[13]+SECS
PI=math.pi
def limb():
    # Interpolation on the original grid at 4840 K, log g 4.60, [M/H] -0.03.
    return np.asarray([0.4581416, 0.18412896])
def setup(directory,refit=False):
    global HERE,AC
    HERE=Path(directory)
    shutil.copyfile(A.parent/'visit_kernel.cpp',HERE/'visit_kernel.cpp')
    if refit:
        AC=HERE/'noise'
        AC.mkdir(exist_ok=True)
# From src/hip_host_evidence.py
RE=(R_earth/R_sun).value

AR=(GM_sun.value*(86400./(2.*PI))**2)**(1./3.)/R_sun.value

# From src/hip_chain.py
def quant(x,axis=0):return np.quantile(np.asarray(x),[.025,.16,.50,.84,.975],axis=axis)

def values(z):
    q=quant(z)
    return [q[2],q[2]-q[1],q[3]-q[2],q[0],q[4]]

def rhat(x):
    # rank normalized split Rhat on independent ensemble runs, *not* walkers.
    # Each half-run supplies one chain, with the walker positions pooled per step.
    m,n=x.shape
    def f(y):
        a=rankdata(y).reshape(m,n)
        v=ndtri((a-.375)/(m*n+.25));w=np.mean(np.var(v,axis=1,ddof=1));b=np.var(v.mean(1),ddof=1)
        return np.sqrt((n-1)/n+b/w)
    return max(f(x),f(abs(x-np.median(x))))

# From src/hip_phot.py
def duration(p,k,b,a):
    return p/np.pi*np.arcsin(np.sqrt(((1+k)**2-b*b)/(a*a-b*b)))

# From src/tic425_leo.py
def others_k(t):return models()[1:]

def residual(t,s,mode='pdc'):
    v=lc(t,s,mode)
    y=v.y.copy()
    for m in others_k(t):
        g=template(m,delta(v.t,m.period,m.epoch),v.dt)
        y/=1.-g*m.depth*1e-6*v.fac
    return v,y

# From src/hip_visit_kernel.py
@lru_cache(None)
def fastkepler():
    lib=HERE/'visit_kernel_c.so';src=HERE/'visit_kernel.cpp'
    if not lib.exists() or lib.stat().st_mtime<src.stat().st_mtime:
        tmp=lib.with_suffix(f'.{os.getpid()}.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-fPIC','-shared',str(src),'-o',str(tmp)],check=True)
        tmp.replace(lib)
    c=ct.CDLL(str(lib))
    ptr=ct.c_void_p
    c.trace.argtypes=[ct.c_int]+[ptr]*3+[ct.c_double]*8+[ct.c_int,ptr,ptr]
    c.trace.restype=ct.c_int
    c.whiten.argtypes=[ct.c_int]+[ptr]*6+[ct.c_double]*3
    c.whiten.restype=ct.c_double
    return c

def dbl(a):return np.ascontiguousarray(a,dtype='d')

# From src/tic425_activity.py
@lru_cache(80)
def series(s,source='pdc',nb=6):
    v,y=residual(T,s,source)
    if s==13:nb=1
    q=v.ok.copy()
    # TESS FFI products without per-point SAP errors.
    sc=np.median(y[q]); f=1.e6*(y[q]/sc-1)/v.fac
    t=v.t[q]
    white=mad(np.diff(f)[np.diff(t)<v.dt*1.6])/np.sqrt(2)
    e=1.e6*v.e[q]/v.y[q]/v.fac
    if not .3*white<np.median(e)<2*white:e=np.full_like(t,white)
    # Only isolated spikes. No lower cut on transit depths.
    df=f-median_filter(f,size=5,mode='nearest')
    valid=abs(df)<8*white
    ii=np.flatnonzero(q)[valid]//nb
    w=e[valid]**-2
    den=np.bincount(ii,weights=w)
    n=np.bincount(ii)
    ok=n>=max(1,nb//2)
    avg=lambda x:np.bincount(ii,weights=x[valid]*w)[ok]/den[ok]
    tt=avg(t);err=den[ok]**-.5;f=avg(f)
    # Each separate orbit gets a different offset. No cross-gap conditioning.
    seg=np.cumsum(np.r_[0,np.diff(tt)>.35])
    # Treat tiny islands within long gaps as missing.
    keep=np.bincount(seg)[seg]>max(4,.35/(v.dt*nb))
    t=tt[keep];err=err[keep];f=f[keep];seg=seg[keep]
    tx=t+(seg-seg[0])*800.
    X=np.array([(seg==j)*1. for j in np.unique(seg)]).T
    d=SimpleNamespace(t=t,err=err,y=f,gap=seg,X=X,tx=tx,s=s,nb=nb,dt=v.dt*nb,raw=avg(y[q])[keep],n=len(t),wn=white)
    return d

def kernel(theta,kind='sho',short=True):
    a,r,b,c,e=np.exp(theta)
    if kind=='sho':
        k=terms.SHOTerm(sigma=a,rho=r,Q=1.2)
    elif kind=='rot':
        k=terms.RotationTerm(sigma=a,period=r,Q0=1.5,dQ=.5,f=.55)
    elif kind=='mat':
        k=terms.Matern32Term(sigma=a,rho=r)
    elif kind=='smooth':
        k=terms.SHOTerm(sigma=a,rho=r,Q=2.5)
    if short:k+=terms.Matern32Term(sigma=b,rho=c)
    return k

def gram(g,Y):
    A=np.asarray(Y,dtype='f8',order='C')
    Z=np.empty_like(A)
    driver.solve_lower(g._t,g._c,g._U,g._W,A,Z)
    return Z.T@(Z/g._d[:,None])

def likelihood(z,d,kind='sho',protect=False,ret=False):
    if protect:
        m=body(0)
        select=abs(delta(d.t,m.period,m.epoch))>.825*m.days
    else:select=slice(None)
    t=d.tx[select];x=d.X[select];y=d.y[select];err=d.err[select]
    gp=GaussianProcess(kernel(z,kind))
    gp.compute(t,diag=(err*np.exp(z[4]))**2)
    a=gram(gp,np.column_stack([y,x]))
    alpha=np.linalg.solve(a[1:,1:],a[1:,0])
    if ret:return gp,alpha,select
    return -.5*(np.log(gp._d).sum()+np.linalg.slogdet(a[1:,1:])[1]+a[0,0]-alpha@a[1:,0]+(len(y)-len(alpha))*np.log(2*np.pi))

def fit(s,source,kind,protect=False,nb=6):
    d=series(s,source,nb)
    key=f'{s}_{source}_{kind}_{int(protect)}_{nb}'
    p=AC/(key+'.json')
    if p.exists():return json.loads(p.read_bytes())
    # Wide hyperparameter ranges, shrink only the photometric scale.
    lo=np.array([15.,.5 if kind=='mat'else 1.5,1.,.012,.65])
    hi=np.array([60000.,40.,8000.,.9,2.0])
    def fn(z):
        try:
            return -likelihood(z,d,kind,protect)+.5*(z[-1]/.14)**2
        except (ValueError,np.linalg.LinAlgError,RuntimeError):return np.inf
    fits=[]
    for period in ([1.1,4.] if kind=='mat'else[4.,9.2264,19.]):
        z=np.log([max(40.,np.std(d.y)),period,280.,.135,1.])
        opt=minimize(fn,z,method='L-BFGS-B',bounds=list(zip(np.log(lo),np.log(hi))),options={'ftol':1.e-11,'maxiter':170})
        fits.append(opt)
    opt=min(fits,key=lambda o:o.fun)
    a,r,b,c,e=np.exp(opt.x)
    rec=dict(s=s,source=source,kind=kind,protect=protect,nb=nb,key=key,A=a,P=r,B=b,rho=c,scale=e,n=d.n,ln=-opt.fun,success=bool(opt.success),theta=opt.x.tolist())
    p.write_text(json.dumps(rec,indent=1))
    return rec

# From src/tic425_joint.py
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

# From src/tic425_phase.py
def model(d,m,phase=0.,factor=1.,shift=0.):
    x=delta(d.t,m.period*factor,m.epoch+phase*m.period+shift)
    return template(m,x,d.dt)

def normalize(s,src='pdc',kind='rot',nb=6,how='free',protect=False):
    d=series(s,src,nb)
    pars=fit(s,src,kind,protect,nb)
    gp,_,_=likelihood(pars['theta'],d,kind,False,True)
    X=d.X.copy();y=d.y.copy()
    for b in models()[1:]:
        g=model(d,b)
        if not np.any(g>.1):continue
        if how=='free':X=np.c_[X,g]
        if how=='visits':
            c=np.rint((d.t-b.epoch)/b.period)
            for j in np.unique(c[g>.2]):X=np.c_[X,g*(c==j)]
    U=gp.apply_inverse(X)
    V=np.linalg.inv(U.T@X)
    def apply(v):
        return gp.apply_inverse(v)-U@(V@(U.T@v))
    return SimpleNamespace(d=d,m=body(0),gp=gp,X=X,U=U,V=V,apply=apply,y=y,py=apply(y),s=s)

def stats(num,den,ref):
    ok=den>1.e-10
    safe=np.where(ok,den,np.inf)
    return dict(num=num,den=den,depth=num/safe,se=np.where(ok,safe**-.5,np.inf),z=num/np.sqrt(safe),gain=num*ref-.5*den*ref**2)

def qr(u,g):
    den=g@u.apply(g)
    return stats(-g@u.py,den,u.m.depth)

def summary(u):
    y=u.y;d=u.d;m=u.m
    g=model(d,m)
    return qr(u,g)

def phases(u,nphase=4096,chunk=128):
    d=u.d;m=u.m;f=np.arange(-nphase//2,nphase//2)/nphase
    y=u.py
    obs=[];exact=[]
    # Evaluate all periodic trains, preserving cross terms at separate visits.
    # Work in small batches so no n x n inverse covariance is needed.
    times=delta(d.t,m.period,m.epoch)
    z=model(d,m);alt=u.apply(z)*m.depth+y
    for start in range(0,len(f),chunk):
        l=f[start:start+chunk]
        dx=delta(times[:,None],m.period,l[None,:]*m.period)
        g=template(m,dx,d.dt)
        use=(g>.10).sum(0)
        C=u.apply(g);den=np.einsum('ij,ij->j',g,C)
        q=stats(-y@g,den,m.depth)
        q2=stats(-alt@g,den,m.depth)
        obs.append(pd.DataFrame(dict(phase=l,days=l*m.period,s=u.s,npt=use,eff=g.sum(0)*d.dt/m.days,
                  **q,after=q2['num'],after_z=q2['z'],after_gain=q2['gain'])))
    out=pd.concat(obs,ignore_index=True)
    np.testing.assert_allclose(summary(u)['z'],out.z.iloc[len(f)//2],atol=2.e-7,rtol=1.e-6)
    return out

def combine(df,col='num',ref=None):
    if ref is None:ref=body(0).depth
    z=df.groupby('phase').agg(num=(col,'sum'),den=('den','sum'),npt=('npt','sum'),eff=('eff','sum'),days=('days','first')).reset_index()
    for k,r in stats(z.num.to_numpy(),z.den.to_numpy(),ref).items():z[k]=r
    return z

