"""Conditional, un-folded comparison of planetary and stellar eclipses.

Local predictive volume around each identified clock, with a shared Matérn-3/2
time scale and amplitude and an independent realization and error multiplier
per visit. Relative model support, not a false-alarm or false-positive
probability. The candidate search, multiplicity, outside eclipses, velocities,
and frequency of the putative blends are not included here. Period aliases are
conditioned on separately. Stellar pairs follow the simple MS grid and priors
in hip_binary_evidence, with the modifications explicitly made below.
"""
from tic425_phot import *
def star(t):
    assert t==T
    return SimpleNamespace(R=.729818,M=.77,em=.087843,er=.05207,teff=4792.,u=.417,v=.238,secs=SECS,full=[13],d=body(0).days)
U=HOME
from hip_visit_kernel import Visits
from hip_host_evidence import AR,RE,trunc,rp_density
from hip_binary_evidence import Pair,grid as dwarfgrid,lookup
from scipy.special import ndtri,betaincinv
from math import exp,log,sin,pi,isfinite
import dynesty,math,time,sys
EC=U/'eclipses'; EC.mkdir(exist_ok=True)
@lru_cache(None)
def record(t,mult=1.,sample='pdc'):
    m=body(0)
    ss=list(allvis('sap' if 'sap' in sample else 'pdc','mask' if 'cut' in sample else 'sub',binwin=5))
    if 'strict'in sample:ss=[w for w in ss if w.cy not in (-27,128)]
    ss.sort(key=lambda w:w.tc)
    for w in ss:
        w.ap=w.mode;w.sec=w.s;w.exptime=w.dt
        assert abs(w.cy/mult-round(w.cy/mult))<1e-6
        w.cy=round(w.cy/mult)
    assert len(ss)>1
    o=SimpleNamespace(P0=m.period*mult,E0=m.epoch,s=ss,
                     x=np.hstack([w.x for w in ss]),y=np.hstack([w.y for w in ss]),
                     X=np.vstack([w.X for w in ss]),s2=np.hstack([w.err**2 for w in ss]),
                     cy=np.hstack([np.full(w.n,w.cy)for w in ss]))
    return o
def setup(a,t,mult,sample,ns):
    a.h=h=star(t);a.sample=sample;a.ns=ns
    a.w=Visits(sample,ns=ns,record=record(t,mult,sample))
    a.P=a.w.o.P0;a.E=a.w.o.E0
    a.lo=min(a.w.cy);a.hi=max(a.w.cy)
    a.width=h.d*1.15
    a.logA=log({J:150.,A:80.,B:90.}.get(t,130.))
    a.offset=-round(float((.5*np.log(a.w.o.s2)+.5).sum()),-1)
    a.scalenames=['lns'+str(s.sec)+'_'+str(s.cy) for s in a.w.o.s]
def timing(a,u):
    dp=a.width*(u[1]-u[0])/(a.hi-a.lo)
    return a.E+(u[0]-.5)*a.width-a.lo*dp,a.P+dp
def trnoise(a,x,u):
    x[0:2]=timing(a,u)
    x[2]=trunc(u[2],a.logA,1.35,-2.,8.)
    x[3]=log(.0125)*(1.-u[3])
    x[4:]=.15*ndtri(2.8665157188e-7+.99999942669686*u[4:])
class Stellar(Pair):
    def __init__(self,t,branch,place='blend',mult=1.,sample='pdc',ns=5):
        self.branch=branch;self.place=place
        self.two=branch.startswith(('pair','flip'))
        self.rev=branch.startswith(('occult','flip'))
        self.circ=branch.endswith('circ')
        assert branch in ('primary','occult','pair','flip','paircirc','flipcirc','primarycirc','occultcirc')
        setup(self,t,mult,sample,ns)
        self.parity=(np.rint(self.w.cy).astype(int)%2==1)
        self.g=dwarfgrid()
        self.names=['epoch','P','m1','m2','z1','z2','light','bi','e','w','zU','zV','zU2','zV2','lnA','lnrho']+self.scalenames
        self.ndim=len(self.names)
    def pt(self,u):
        x=super().pt(u)
        x[0:2]=timing(self,u)
        x[14]=trunc(u[14],self.logA,1.35,-2.,8.)
        if self.place=='direct':
            x[2]=trunc(u[2],self.h.M,self.h.em,.081,1.98)
            x[3]=.08+(x[2]-.08)*u[3];x[6]=1.
            if not self.rev:x[7]=1.-(1.-u[7])**3
        elif self.place=='bound':
            x[2]=.082*exp(log(self.h.M/.082)*u[2])
            x[3]=.08+(x[2]-.08)*u[3]
            r1,g1,_,_=lookup(self.g,x[2]);r2,g2,_,_=lookup(self.g,x[3])
            r0,g0,_,_=lookup(self.g,self.h.M)
            x[6]=(r1**2*exp(g1-g0+.12*x[4])+r2**2*exp(g2-g0+.12*x[5]))/r0**2
            x[6]*=exp(.23*ndtri(1.e-7+.9999998*u[6]))
        elif self.place=='neighbor':
            x[6]=.00250*exp(.37*ndtri(1.e-7+.9999998*u[6]))
        else:assert self.place=='blend'
        return x
    def loglike(self,x):
        if self.place=='bound' and x[6]>.5:return -1.e35
        l=super().loglike(x)
        if not self.rev and self.place=='direct':
            l+=log(3.)+2./3.*log(max(1.-x[7],1.e-100))
        return l
class Planet:
    def __init__(self,t,branch,place='target',mult=1.,sample='pdc',ns=5):
        self.branch=branch;self.place=place
        setup(self,t,mult,sample,ns)
        self.names=['epoch','P','lnA','lnrho']+self.scalenames
        if branch!='null':
            self.names+=['mass','rad','rp','ib','e','w','u','v']
        self.ndim=len(self.names)
    def pt(self,u):
        x=u.copy();j=4+len(self.scalenames)
        trnoise(self,x[:j],u[:j])
        if self.branch=='null':return x
        h=self.h
        z=ndtri(2.8665157188e-7+.99999942669686*u[j:])
        e=betaincinv(.867,3.03,u[j+4])
        if self.branch=='multi':e=.055*math.sqrt(-2*log(max(1.-u[j+4],1.e-30)))
        if self.branch=='circ':e=0.
        x[j:]=h.M+z[0]*h.em,h.R+z[1]*h.er,.5+19.5*u[j+2],u[j+3],e,2*pi*u[j+5],h.u+.08*z[6],h.v+.08*z[7]
        return x
    def params(self,x):
        m,r,rp,ib,e,w,u,v=x[-8:]
        a=AR*(m*x[1]*x[1])**(1./3.)/r;k=rp*RE/r;b=(1.+k)*ib
        pr=(1.+k)/a*(1.+e*sin(w))/(1.-e*e)
        return a,k,b,pr
    def loglike(self,x):
        if self.branch=='null':return self.w.ll(self.w.o.y,x[4:],exp(x[2]),exp(x[3]))-self.offset
        m,r,rp,ib,e,w,u,v=x[-8:]
        if m<=0 or r<=0 or min(u,u+2*v,1-u-v)<0:return -1.e35
        a,k,b,pr=self.params(x)
        if a*(1.-e)<=1.+k:return -1.e35
        z=self.w.curve(x[0],x[1],k,b,a,e,w,u,v)
        ll=self.w.ll(z,x[4:-8],exp(x[2]),exp(x[3]))-self.offset+log(pr)+log(19.5*rp_density(rp,m))
        return ll if isfinite(ll) else -1.e35
def run(t,branch,place='target',mult=1.,sample='pdc',seed=742913,nlive=300,ns=5,walks=36,stop=.095):
    f=EC/f'{t}_{mult:g}x_{sample}_{place}_{branch}_{seed}_{nlive}'
    if f.with_suffix('.json').exists():return
    cls=Planet if place=='target' else Stellar
    model=cls(t,branch,place,mult,sample,ns)
    print('start',f.name,model.ndim,model.w.n,flush=True)
    tic=time.monotonic()
    s=dynesty.NestedSampler(model.loglike,model.pt,model.ndim,nlive=nlive,
        bound='multi',sample='rwalk',bootstrap=0,walks=walks,rstate=np.random.default_rng(seed))
    def progress(z,i,n,*a,**kw):
        if i%(5*nlive)==0:print('step',branch,place,i,n,round(time.monotonic()-tic,1),round(z.logz,3),round(z.delta_logz,3),flush=True)
    s.run_nested(dlogz=stop,print_func=progress)
    b=s.results
    tab=pd.DataFrame(b.samples,columns=model.names)
    if branch!='null':
        cols='a k b pr' if cls==Planet else 'a k f b b2 pr u v u2 v2 dt'
        tab[cols.split()]=[model.params(x)for x in b.samples]
    tab=tab.assign(logL=b.logl,logwt=b.logwt,ncall=b.ncall)
    if place=='direct' and not model.rev:tab['logjac']=np.log(3.)+2./3.*np.log(np.clip(1.-tab.bi,1.e-100,None))
    else:tab['logjac']=0.
    tmp=f.with_suffix('.tmp')
    tab.to_parquet(tmp,index=False);tmp.replace(f.with_suffix('.parquet'))
    info=dict(tic=t,mult=mult,sample=sample,branch=branch,place=place,seed=seed,nlive=nlive,ns=ns,walks=walks,offset=model.offset,logZ=b.logz[-1],err=b.logzerr[-1],
        version=dynesty.__version__,elapsed=time.monotonic()-tic,ncall=int(b.ncall.sum()),file=f.name)
    f.with_suffix('.json').write_text(json.dumps(info,indent=2))
    print('done',info,flush=True)
def suite(t,mult=1.,sample='pdc',seed=742913,nlive=300,subset='standard'):
    planets=[('target',k) for k in ['multi','field','null','circ']]
    pairs=[(loc,k) for k in ('primary','occult','paircirc','flipcirc','pair','flip') for loc in ('direct','blend','bound')]
    if t==T:pairs+=[('neighbor',k) for k in ('primary','occult','paircirc','flipcirc','pair','flip')]
    opts=dict(standard=planets+pairs,planets=planets,short=planets[:2]+pairs[:6],pairs=pairs,primary=pairs[:6],double=pairs[6:])
    opts['neighbors']=pairs[-6:]
    opts['double']=pairs[6:18]
    opts['base']=planets+pairs[:18]
    for place,branch in opts[subset]:
        run(t,branch,place,mult,sample,seed,nlive)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        name,s,tag,mult,seed,nlive=arg.split(':')
        suite(dict(T=T)[name],float(mult),s,int(seed),int(nlive),tag)

