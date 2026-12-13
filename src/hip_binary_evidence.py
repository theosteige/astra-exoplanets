"""Additional conditional test of unresolved stellar eclipses near the P40 clock.
No priors on field star counts, no external constraints, no search significance.
Different from TRICERATOPS and should not be combined with its probabilities.
"""
from hip_host_evidence import *
from functools import lru_cache
from scipy.special import softmax
from math import pi,atan2,sqrt,sin,cos,exp,log
EB=ALT/'eclipses';EB.mkdir(exist_ok=True)
@lru_cache(None)
def grid():
    h=stellar_grid()[0]
    m=np.linspace(.08,1.98,2001)
    rad=np.interp(m,h.m,h.r)
    tep=np.interp(m,h.m,h.teff)
    lg=np.interp(m,h.m,h.logg)
    mag=np.interp(m,h.m,np.log(h['T']))
    src=next(Path('.validation/lib').glob('python*/site-packages/triceratops/data/ldc_tess.csv'))
    t=pd.read_csv(src)
    t=t[(t.logg>=4.)&(t.logg<=5.)&(t.Z==0.)&(t.Teff<=9000.)]
    t=t.groupby(['logg','Teff']).mean().reset_index()
    def coeff(name):
        r=t.pivot(index='logg',columns='Teff',values=name).sort_index().sort_index(axis=1)
        assert r.isna().sum().sum()==0
        return RegularGridInterpolator((r.index,r.columns),r.to_numpy())(np.c_[np.clip(lg,4.,5.),np.clip(tep,r.columns.min(),r.columns.max())])
    return np.stack([rad,mag,coeff('aLSM'),coeff('bLSM')],1)
def lookup(g,m):
    x=(m-.08)*(2000./1.90)
    i=min(int(x),1999)
    h=x-i
    return g[i]*(1-h)+g[i+1]*h
def delay(e,w,p):
    # elapsed time from first conjunction to the next minus P/2
    q=sqrt(1.-e*e)
    a=atan2(q*cos(w),e+sin(w));b=atan2(-q*cos(w),e-sin(w))
    return (((b-a-e*(sin(b)-sin(a)))%(2.*pi))/(2.*pi)-.5)*p
class Pair:
    def __init__(self,branch='primary',sample='main',ns=3):
        # The more massive star is eclipsed at even passages for 'primary'.
        # For 'occult' the smaller star is occulted at even passages.
        self.branch=branch;self.sample=sample;self.ns=ns
        self.two=branch.startswith(('pair','flip'))
        self.rev=branch.startswith(('occult','flip'))
        self.circ=branch.endswith('circ')
        assert branch in ('primary','occult','pair','flip','paircirc','flipcirc','primarycirc','occultcirc')
        self.w=Visits(USE[sample],ns=ns)
        self.parity=(np.rint(self.w.cy).astype(int)%2==1)
        self.g=grid()
        self.names=['epoch','P','m1','m2','z1','z2','light','bi','e','w','zU','zV','zU2','zV2','lnA','lnrho']+['lns'+str(s.sec) for s in self.w.o.s]
        self.ndim=len(self.names)
        self.E=self.w.o.E0;self.P=self.w.o.P0
        self.offset={'main':-16315.,'orig':-12900.,'qlp':-16000.,'sap':-16000.,'fast':-16000.}[sample]
    def pt(self,u):
        x=u.copy()
        q=ndtri(2.8665157188e-7+.99999942669686*u)
        x[0]=self.E+(u[0]-.5)*.1664
        x[1]=self.P+(u[1]-.5)*(.26*.88/53.)
        # log-uniform mass for the larger component and uniform companion mass
        x[2]=.12*exp(log(1.98/.12)*u[2]);x[3]=.08+(x[2]-.08)*u[3]
        x[4:6]=q[4:6]
        x[6]=.0005*exp(log(.50/.0005)*u[6])
        if self.circ:x[8]=0.;x[9]=0.
        elif self.two:
            # generous prior for alternating eclipses, forces timing proximity
            ec=.008*(u[8]-.5);es=u[9]-.5
            x[8]=sqrt(ec*ec+es*es);x[9]=atan2(es,ec)
        else:
            x[8]=betaincinv(.867,3.03,u[8]);x[9]=2.*pi*u[9]
        x[10:14]=q[10:14]
        x[14]=trunc(u[14],log(75.),1.35,-2.,8.)
        x[15]=log(.0125)*(1.-u[15])
        x[16:]=.15*q[16:]
        return x
    def params(self,x):
        t,p,m1,m2,z1,z2,light,bi,e,w,zu,zv,zu2,zv2=x[:14]
        r1,g1,u1,v1=lookup(self.g,m1)
        r2,g2,u2,v2=lookup(self.g,m2)
        r1*=exp(.06*z1);r2*=exp(.06*z2)
        a1=AR*((m1+m2)*p*p*(4 if self.two else 1))**(1./3.)
        if self.rev:
            r1,r2,g1,g2,u1,u2,v1,v2=r2,r1,g2,g1,u2,u1,v2,v1
        a=a1/r1;k=r2/r1;f=1./(1.+k*k*exp(g2-g1))
        b=(1.+k)*bi
        es=e*sin(w)
        b2=b/k*(1.+es)/(1.-es)
        pr=(1.+k)/a*(1.+es)/(1.-e*e)
        return a,k,f,b,b2,pr,u1+.075*zu,v1+.075*zv,u2+.075*zu2,v2+.075*zv2,delay(e,w,2.*p if self.two else p)
    def resid(self,x,par):
        a,k,f,b,b2,pr,u,v,u2,v2,dt=par
        t,p=x[0],x[1]
        light,e,w=x[6],x[8],x[9]
        orbit=2.*p if self.two else p
        z=self.w.curve(t,p,k,b,a,e,w,u,v,f*light,orbit)
        if self.two:
            other=self.w.curve(t+dt,p,1./k,b2,a/k,e,w+pi,u2,v2,(1.-f)*light,orbit)
            z[self.parity]=other[self.parity]
        return z
    def loglike(self,x):
        par=self.params(x)
        a,k,f,b,b2,pr,u,v,u2,v2,dt=par
        if min(u,u+2.*v,1.-u-v)<0. or (self.two and min(u2,u2+2.*v2,1.-u2-v2)<0.) or a*(1.-x[8])<=1.+k:return -1.e35
        z=self.resid(x,par)
        ll=self.w.ll(z,x[16:],exp(x[14]),exp(x[15]))-self.offset+log(pr)
        return ll if math.isfinite(ll) else -1.e35
def run(branch,seed,nlive,sample='main',ns=3,walks=42,stop=.08):
    f=EB/f'{sample}_{branch}_{seed}_{nlive}'
    if f.with_suffix('.json').exists():return
    model=Pair(branch,sample,ns=ns)
    print('start',branch,seed,nlive,model.ndim,flush=True)
    tic=time.monotonic()
    s=dynesty.NestedSampler(model.loglike,model.pt,model.ndim,nlive=nlive,
        bound='multi',sample='rwalk',bootstrap=0,walks=walks,rstate=np.random.default_rng(seed))
    def progress(z,i,n,*a,**kw):
        if i%nlive==0:print('step',branch,i,n,round(time.monotonic()-tic,1),round(z.logz,3),round(z.delta_logz,3),flush=True)
    s.run_nested(dlogz=stop,print_func=progress)
    b=s.results
    a=pd.DataFrame(b.samples,columns=model.names)
    pars=pd.DataFrame([model.params(x)for x in b.samples],columns='a k f b b2 pr u v u2 v2 dt'.split())
    tab=pd.concat([a,pars],axis=1).assign(logL=b.logl,logwt=b.logwt,ncall=b.ncall)
    tmp=f.with_suffix('.tmp')
    tab.to_parquet(tmp,index=False);tmp.replace(f.with_suffix('.parquet'))
    info=dict(sample=sample,branch=branch,seed=seed,nlive=nlive,ns=ns,walks=walks,offset=model.offset,logZ=b.logz[-1],err=b.logzerr[-1],
        version=dynesty.__version__,elapsed=time.monotonic()-tic,ncall=int(b.ncall.sum()))
    f.with_suffix('.json').write_text(json.dumps(info,indent=2))
    print('done',info,flush=True)
def check():
    rng=np.random.default_rng(315)
    for name in ['primary','occult','pair','flip','paircirc','flipcirc']:
        model=Pair(name,ns=5)
        a=[]
        for j in range(80):
            x=model.pt(rng.uniform(size=model.ndim))
            if not j:x[2]=1.0;x[3]=.91;x[8]=0.;x[9]=0.
            h=model.loglike(x)
            if h<-1.e10:continue
            par=model.params(x)
            r=model.resid(x,par)
            assert np.isfinite(r).all()
            a.append(h)
            if not j and model.two:
                p=par
                assert abs(par[-1])<1.e-8
                # independently compute the separation for a circular orbit
                # and verify both stellar disks and both detector orientations
                t=x[0];p=x[1]
                w=model.w
                time1=w.t-(t-model.E)-(p-model.P)*w.cy
                htime=w.ex[:,None]*((np.arange(w.ns)+.5)/w.ns-.5)
                arg=pi/p*(time1[:,None]+htime)
                A,k,f,b,b2,pr,u,v,u2,v2,dt=par
                z=np.hypot(A*np.sin(arg),b*np.cos(arg))
                q=batman._quadratic_ld._quadratic_ld(z.ravel(),k,u,v,1).reshape(-1,w.ns)
                q2=batman._quadratic_ld._quadratic_ld((z/k).ravel(),1./k,u2,v2,1).reshape(-1,w.ns)
                m=w.o.y-(np.where(model.parity,(q2.mean(1)-1)*(1.-f),(q.mean(1)-1)*f))*x[6]*1.e6
                assert np.max(abs(r-m))<.01
        print(name,len(a),round(max(a),3))
    assert abs(delay(0.,.57,81.5))<.00001
    assert abs(delay(.001,0.,80.)-.001*160./pi)<.00001
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='check':check();continue
        b,i,n,s,ns,walk=arg.split(':')
        run(b,int(i),int(n),s,int(ns),int(walk))
