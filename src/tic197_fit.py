"""Joint image-derived FFI and SPOC transit fits with alternative apertures.
Local evidence only. Includes geometric transit factor for eccentric priors.
No automated false-positive claim from these selected events.
"""
from tic197_flux import *
from tic197_train import shape,summary
from hip_host_evidence import RE,AR,trunc
from scipy.special import ndtri,betaincinv,logsumexp,softmax
import dynesty,time
from math import exp,log,sin,pi
JOINT=OUT/'fit';JOINT.mkdir(exist_ok=True)
def variant(name):
    a=name.split('-');ap=a[0];opt=set(a[1:])
    which=SECS
    if 'ffi' in opt:which=(28,95)
    if 'tp' in opt:which=(1,105,106)
    for s in SECS:
        if f'no{s}' in opt:which=tuple(i for i in which if i!=s)
    return ap,opt,which
def record(name):
    ap,opt,which=variant(name)
    span=.65 if 'short' not in opt else .36
    o=series(ap,span,members=which)
    if 'B' in opt:
        # Translate the flux and its quoted error to ppm lost from B instead.
        ratio=np.concatenate([np.full(s.n,s.ratio) for s in o.s])
        assert (ratio>0.).all()
    else:ratio=np.ones(len(o.y))
    o.ratio=ratio
    return o
def physprior(x,z,opt):
    if 'B' in opt:
        mass=.480547+.024*z[6]
        radius=.48255+.018*z[7]
        u=.33+.10*z[8];v=.34+.095*z[9]
    else:
        mass=.62+.0806364*z[6]
        radius=.603452+.065608*z[7]
        u=.365+.09*z[8];v=.26+.09*z[9]
    if 'emp' in opt:
        mass=(.485452 if 'B' in opt else .588039)+.022*z[6]
        radius=(.48743 if 'B' in opt else .600148)+.021*(.46*z[6]+np.sqrt(1.-.46**2)*z[7])
    x[6:10]=mass,radius,u,v
class Estimator:
    def __init__(self,name,ns=5):
        self.name=name;self.ap,self.opt,self.members=variant(name);self.ns=ns
        self.w=Visits(name,ns=ns,record=record(name));self.off=-round((np.log(np.sqrt(self.w.o.s2))+.5).sum(),-1)
        self.names='epoch period k ib e om M R u v la lr'.split()
        self.base=12;self.n=self.w.nw
        self.names+=[f'ls{s}' for s in self.members]
        self.pnames=self.names.copy()
        self.separate='split' in self.opt
        if self.separate:self.names+=[f'la{s}' for s in self.members]
        self.circ='circ'in self.opt
        self.null='null'in self.opt
        self.odd='odd'in self.opt
        if self.odd:self.names+=['asym']
        if self.null:self.names=self.names[10:]
        self.ndim=len(self.names)
        if self.separate:
            self.comp=[]
            for h in self.w.o.s:
                o=SimpleNamespace(P0=PR,E0=T0,s=[h],x=h.x,cy=np.full(h.n,h.cy),y=h.y,s2=h.s2,sec=[h.sec],X=np.c_[np.ones(h.n),h.x])
                self.comp.append(Visits(name,ns=ns,record=o))
        self.idx=np.cumsum([0]+[s.n for s in self.w.o.s])
    def pt(self,u):
        x=u.copy()
        z=ndtri(u*.9999998+1.e-7)
        if not self.null:
            x[0]=T0+(u[0]-.5)*.18;x[1]=PR+.18*(u[1]-u[0])/73.
            x[2]=.0005+.1095*u[2]
            x[4]=0. if self.circ else betaincinv(.867,3.03,u[4])
            if 'lowe' in self.opt:x[4]=min(.98,.055*np.sqrt(-2.*np.log1p(-u[4])))
            x[5]=2*pi*u[5]
            physprior(x,z,self.opt)
        i=0 if self.null else 10
        x[i]=trunc(u[i],log(360.),1.6,-2.,10.)
        x[i+1]=log(.0125)*(1.-u[i+1])
        x[i+2:i+2+self.n]=.15*z[i+2:i+2+self.n]
        if self.separate:x[i+2+self.n:i+2+2*self.n]=.85*z[i+2+self.n:i+2+2*self.n]
        if self.odd:x[-1]=2.*u[-1]-1.
        return x
    def like(self,x):
        o=self.w.o
        if self.null:y=o.y;lg=0.;i=0
        else:
            i=10
            t,p,k,ib,e,om,m,r,u,v=x[:i]
            a=AR*(m*p*p)**(1./3.)/r;b=(1.+k)*ib
            if min(u,u+2*v,1.-u-v)<0. or a*(1.-e)<1.+k:return -1.e35
            geo=(1.+k)/a*(1.+e*sin(om))/(1.-e*e);lg=log(geo)
            y=self.w.curve(t,p,k,b,a,e,om,u,v)
            if self.odd:
                y=o.y+(y-o.y)*np.where(o.cy%2,1.-x[-1],1.+x[-1])
            if 'B' in self.opt:y=o.y+(y-o.y)*o.ratio
        la,lr=x[i:i+2];j=i+2
        if self.separate:
            ll=0.
            for v,(p,q) in enumerate(zip(self.idx,self.idx[1:])):
                ll+=self.comp[v].ll(y[p:q],x[j+v:j+v+1],exp(la+x[j+self.n+v]),exp(lr))
        else:ll=self.w.ll(y,x[j:j+self.n],exp(la),exp(lr))
        if not np.isfinite(ll):return -1.e35
        return ll-self.off+lg
def files(name):return [f for f in sorted(JOINT.glob(name+'_*.parquet')) if f.stem.rsplit('_',1)[0]==name]
def readfit(name='main'):
    a=[]
    for p in files(name):
        v=pd.read_parquet(p)
        v.logwt-=logsumexp(v.logwt.values)
        a.append(v)
    return pd.concat(a,ignore_index=True)
def fit(name,seed,nlive=320,ns=5):
    h=Estimator(name,ns);f=JOINT/f'{name}_{seed}'
    if f.with_suffix('.json').exists():return
    print('start',name,h.w.n,h.off,seed,flush=True)
    sam=dynesty.NestedSampler(h.like,h.pt,h.ndim,nlive=nlive,sample='rwalk',bound='multi',walks=40,bootstrap=0,rstate=np.random.default_rng(seed))
    t0=time.monotonic()
    def monitor(s,it,ncall,*args,**kw):
        if it%nlive==0:print('step',name,it,ncall,round(time.monotonic()-t0,2),round(s.logz,3),round(s.delta_logz,3),flush=True)
    sam.run_nested(dlogz=.055,print_func=monitor)
    r=sam.results
    tab=pd.DataFrame(r.samples,columns=h.names)
    if not h.null:
        tab=shape(tab)
        tab['a_AU']=tab.a*tab.R*.00465046726
    tab=tab.assign(logwt=r.logwt,loglike=r.logl)
    tab.to_parquet(f.with_suffix('.parquet'),index=False)
    f.with_suffix('.json').write_text(json.dumps(dict(name=name,seed=seed,nlive=nlive,ns=ns,logz=r.logz[-1],err=r.logzerr[-1],offset=h.off,ncall=int(r.ncall.sum()),elapsed=time.monotonic()-t0,version=dynesty.__version__),indent=1))
    print('done',name,'logz',r.logz[-1],'+/-',r.logzerr[-1],flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        tag,sd,n,ns=(arg+':5').split(':')[:4]
        if int(sd)>0:fit(tag,int(sd),int(n),int(ns))
        ss=summary(readfit(tag));ss.to_csv(JOINT/f'{tag}_summary.csv',index=False)
        print(ss[ss.param.isin('period epoch k dur b Rp e amp rho T28 T68 T95 T105 T106 asym a_AU'.split())].round(6).to_string(index=False),flush=True)
