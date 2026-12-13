"""Time-domain transit measurements for TIC 164767175. Times are BTJD in TDB days."""
from hip_controls import *
import warnings
with warnings.catch_warnings():
    warnings.filterwarnings('ignore',category=SyntaxWarning,module='batman.tests')
    import setuptools,batman
from scipy.optimize import least_squares, minimize,minimize_scalar
from scipy.linalg import solve_triangular, cholesky
from scipy import stats
from dataclasses import dataclass
from functools import lru_cache
import warnings
FIG=Path('figures/hip8152')
# time at a reference transit, period, nominal duration days, initial radius ratio, b
EPH={'long':(4275.9180727,40.75389187,.26429,.023,.38),
     'b':(1393.0855,10.7511248,.143,.025,.66),
     'c':(1398.2869,19.60530,.196,.024,.35),
     'short':(1387.2577,5.839278,.129,.013,.40)}
SEC=[3,30,97,107,108]
@lru_cache(16)
def native(sec):
    with np.load(cache(HIP,sec)) as h:
        a={k:h[k].astype(float) if k not in ('QUALITY','CADENCENO') else h[k] for k in h.files}
    return a
def header(sec):
    return json.load(open(cache(HIP,sec).with_suffix('.json')))
def others(t,ex='long',fac=1.62):
    known=np.zeros(len(t),bool)
    for k,(e,p,d,_,_) in EPH.items():
        if k!=ex:known|=abs(delta(t,p,e))<.5*d*fac
    return known
def valid(q,sec,policy='clean'):
    if policy=='clean':return q==0
    if policy=='cosmic':return ((q&(~(32|64|512|1024)))==0)
    if policy=='scattered':return ((q&~(4096|32768))==0) if sec==97 else (q==0)
    if policy=='all':return ((q&~(4096|32768|128|32|64|512|1024))==0)
    if policy=='no128':return (q&~(4096|32768|32|64|512|1024))==0
    raise ValueError(policy)
def tcenters(sec,k):
    t=native(sec)['TIME']
    e,p,d,r,b=EPH[k]
    for i in range(int(np.ceil((np.nanmin(t)-e-d)/p)),int(np.floor((np.nanmax(t)-e+d)/p))+1):
        yield i,e+i*p
def scaleas(p,m=.91,r=.95):return 4.20832*np.cbrt(m*p*p)/r
def duration(p,k,b,a):
    return p/np.pi*np.arcsin(np.sqrt(((1+k)**2-b*b)/(a*a-b*b)))
def transit(tau,p,k,b,d,u=.36,v=.23,exp=1/720.,n=3):
    # Circular geometry parameterized by T14 in days, not assuming stellar density.
    phase=tau if n==1 else (tau[:,None]+np.linspace(-.5+.5/n,.5-.5/n,n)[None,:]*exp).ravel()
    c=((1.+k)**2-b*b)/(np.sin(np.pi*d/p)**2)
    z=np.sqrt(b*b+c*np.sin((np.pi*2./p)*phase)**2)
    f=batman._quadratic_ld._quadratic_ld(z,k,u,v,1)
    if n>1:f=f.reshape(-1,n).mean(axis=1)
    return (f-1.)*1.e6
def trap(t,d=.257,ing=.0125):
    return np.clip((d*.5-abs(t))/ing,0.,1.)
@dataclass
class Segment:
    sec:int
    cycle:int
    ref:float
    t:np.ndarray
    y:np.ndarray
    err:np.ndarray
    X:np.ndarray
    q:np.ndarray
    cad:np.ndarray
    raw:np.ndarray
    ap:str
    label:str
    def __post_init__(self):
        self.x=self.t-self.ref
        self.n=len(self.t);self.npar=self.X.shape[1]
        self.initialize()
    def initialize(self):
        self.pre=np.linalg.pinv(self.X/self.err[:,None])/self.err[None,:]
    def project(self,y):
        return y-self.X@(self.pre@y)
    def local(self,model):
        return self.y-self.X@(self.pre@(self.y-model))
    def a(self,h):
        # Linear amplitude of a unit-depth dimming with nuisance coefficients profiled.
        g=self.project(h)
        a=np.sum(g**2/self.err**2)
        if a<1e-20:return np.nan,np.inf,np.nan
        dep=-np.sum(self.y*g/self.err**2)/a
        sig=1./np.sqrt(a)
        return dep,sig,dep/sig
def segment(sec,cycle,tc,label='long',field='PDCSAP_FLUX',policy='clean',span=.58,degree=1,protect=True):
    h=native(sec);t=h['TIME'];q=h['QUALITY']
    flux=h[field];err=h[field+'_ERR']
    d=EPH[label][2]
    m=valid(q,sec,policy)&np.isfinite(t+flux+err)&(flux>0)&(err>0)&(abs(t-tc)<span)
    if protect:m&=~others(t,label)
    # Keep only data connected to a transit on gaps shorter than 0.25 d.
    idx=np.flatnonzero(m)
    if len(idx)<35:return None
    groups=np.cumsum(np.r_[0,np.diff(t[m])>.25])
    idx=idx[np.isin(groups,np.unique(groups[abs(t[idx]-tc)<.52*d]))]
    if len(idx)<35:return None
    x=t[idx]-tc
    if (abs(x)<.5*d).sum()<8 or (abs(x)>.66*d).sum()<24:return None
    f=flux[idx]
    base=np.median(f[abs(x)>.6*d])
    # Local constant, linear drift, possibly curvature. Position terms are an optional check.
    X=np.column_stack([((x-x.mean())/span)**j for j in range(degree+1)])
    y=(f/base-1.)*1.e6
    e=err[idx]/base*1.e6
    # Reject isolated outliers far beyond both baseline noise and expected depth.
    noise=max(mad(np.diff(y))/np.sqrt(2.),np.median(e)*.85)
    dy=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
    keep=abs(dy)<max(7.*noise,2500.)
    idx=idx[keep];X=X[keep];y=y[keep];e=e[keep]
    return Segment(sec,cycle,tc,t[idx],y,e,X,q[idx],h['CADENCENO'][idx],flux[idx],field,label)
def getseg(label='long',extra=False,span=None,degree=1,field='PDCSAP_FLUX',policy='clean',sectors=SEC):
    seg=[]
    if span is None:span=float(np.clip(2.9*EPH[label][2],.28,.62))
    for sec in sectors:
        f,pol=field,policy
        if extra and label=='long' and sec==97:f,pol='SAP_FLUX','scattered'
        for i,e in tcenters(sec,label):
            part=segment(sec,i,e,label,f,pol,span,degree)
            if part is not None:seg.append(part)
    return seg
def residual(par,segs,individual=False):
    t0,dp,k,b,d=par[:5]
    u,v=(par[5:7] if len(par)>5 else (.36,.23))
    off=par[7:] if len(par)>7 else np.zeros(len(segs))
    p=EPH[segs[0].label][1]+dp
    out=[]
    for i,s in enumerate(segs):
        dt=s.x-(t0+dp*s.cycle+off[i])
        y=transit(dt,p,k,b,d,u,v)
        out.append(s.project(s.y-y)/s.err)
    return out if individual else np.hstack(out)
def fit(segs):
    e,p,d,k,b=EPH[segs[0].label]
    span=max(1,max(abs(s.cycle) for s in segs))
    lb=[-d*.7,-d*.78/span,.001,.0001,.45*d]
    ub=[d*.7,d*.78/span,.08,.999,1.62*d]
    r=least_squares(residual,[0.,0.,k,b,d],args=(segs,),bounds=(lb,ub),max_nfev=190,x_scale='jac')
    cv=np.linalg.pinv(r.jac.T@r.jac)
    z0=np.hstack([s.project(s.y)/s.err for s in segs])
    err=np.sqrt(np.diag(cv))
    out=dict(label=segs[0].label,sec=','.join(map(str,sorted(set(s.sec for s in segs)))),events=len(segs),n=len(z0),epoch=e+r.x[0],period=p+r.x[1],k=r.x[2],b=r.x[3],durh=r.x[4]*24.,e_epoch=err[0],e_period=err[1],e_k=err[2],e_b=err[3],e_durh=err[4]*24.,dchi=np.sum(z0**2)-2*r.cost,chi=2*r.cost/(len(z0)-5-sum(s.npar for s in segs)))
    return out,r.x
def per_event(segs,par):
    t0,dp,k,b,d=par[:5];u,v=(par[5:7] if len(par)>5 else (.36,.23))
    p=EPH[segs[0].label][1]+dp
    rows=[]
    for s in segs:
        mid=s.ref+t0+s.cycle*dp
        tr=lambda dt:-transit(s.t-mid-dt,p,k,b,d,u,v)/(k*k*1.e6)
        dep,sig,z=s.a(tr(0.))
        f=lambda dt:np.sum((s.project(s.y+k*k*1.e6*tr(dt))/s.err)**2)
        xgrid=np.linspace(-d*.40,d*.40,121)
        val=np.array([f(xx) for xx in xgrid]);best=xgrid[val.argmin()]
        best=minimize_scalar(f,bounds=(best-d/90.,best+d/90.),method='bounded').x
        from scipy.optimize import brentq
        try:
            lo=brentq(lambda v:f(v)-f(best)-1.,best-d*.4,best);hi=brentq(lambda v:f(v)-f(best)-1.,best,best+d*.4)
        except ValueError:lo=np.nan;hi=np.nan
        rows.append(dict(sec=s.sec,cycle=s.cycle,ap=s.ap,t_pred=mid,tobs=mid+best,oc=best*1440,e_lo=(best-lo)*1440,e_hi=(hi-best)*1440,dchi=z*z,depth=dep,err=sig,z=z,nt=np.sum(abs(s.t-mid)<d*.5),n=len(s.t)))
    return pd.DataFrame(rows)
def run():
    out=[]
    for label in EPH:
        for extras,field,policy in [(False,'PDCSAP_FLUX','clean'),(False,'SAP_FLUX','clean'),(True,'PDCSAP_FLUX','clean'),(True,'SAP_FLUX','clean')]:
            if label!='long' and (extras or field!='PDCSAP_FLUX'):continue
            segs=getseg(label,extra=extras,field=field,policy=policy)
            res,par=fit(segs);res.update(extra=int(extras),field=field);out.append(res)
            ev=per_event(segs,par)
            ev.to_csv(OUT/f'{label}_{field}_{int(extras)}_events.csv',index=False)
            if label=='long':print(ev[['sec','tobs','oc','e_lo','e_hi','depth','err','z','nt']].round(4).to_string(index=False))
    out=pd.DataFrame(out)
    print(out[['label','field','extra','n','events','epoch','period','k','b','durh','e_period','dchi','chi']].round(6).to_string(index=False))
    out.to_csv(OUT/'first_native_fits.csv',index=False)
if __name__=='__main__':run()
