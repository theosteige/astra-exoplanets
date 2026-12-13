"""Joint physical transit fits conditional on the observed cycles.

Each visit has its own marginalized linear or quadratic baseline. White
uncertainties are calibrated to observational differences, then rescaled
per instrument. A Matérn process is independent between visits but shares
amplitude and timescale. No stellar density is assumed in the shape fit.
Timing parameters specify offsets in days at the endpoints, for mixing.
"""
from multi_series import *
from hip_chain import Fit,values,rhat
import emcee
from scipy.optimize import least_squares
from scipy.stats import rankdata
from scipy.special import ndtri
import time
F=U/'fit';F.mkdir(exist_ok=True)
def change(t,name):
    opt=dict(mode='sap'if'sap'in name else'pdc',degree=2 if 'quad'in name else 1,others='train'not in name,
              fac=1.65 if 'strict'not in name else 2.,width=3. if 'wide'not in name else 4.1,policy='clean'if 'flags'not in name else'extend',
              binwin=1 if 'native'in name else(5 if t in (G,H)else 3))
    return opt
def selected(t,name):
    ws=list(windows(t,**change(t,name)))
    ws=[w for w in ws if not any(v==f'omit{w.s}'or v==f'drop{w.cy}' for v in name.split('_'))]
    if 'pair'in name and t==J:ws=[w for w in ws if w.cy in [28,42]]
    return ws
class Physical:
    mean=Fit.mean;likelihood=Fit.likelihood
    def __init__(self,t,name='main',specific=None):
        self.name=name;self.t=t
        h=self.h=star(t)if specific is None else specific[0]
        self.s=ws=selected(t,name) if specific is None else specific[1]
        assert len(ws)>1
        self.count=len(ws)
        self.x=np.hstack([w.x for w in ws])
        self.y=np.hstack([w.y for w in ws])
        self.err=np.hstack([w.err for w in ws])
        self.ix=np.hstack([np.full(w.n,i)for i,w in enumerate(ws)])
        self.X=np.vstack([w.X for w in ws])
        self.cy=np.array([w.cy for w in ws]);self.lo=min(self.cy);self.hi=max(self.cy)
        self.tt=np.hstack([w.x-w.x.min()+j*80. for j,w in enumerate(ws)])
        self.long=np.hstack([np.full(w.n,w.s in h.full)for w in ws]).astype(int)
        self.idx=self.long if 'separate'not in name else self.ix
        self.nerr=int(self.idx.max())+1
        self.group=np.cumsum([0]+[w.n for w in ws[:-1]])
        self.s2=self.err**2
        self.gp='white'not in name
        self.pnames=['left','right','k','b','days','u','v']+[f'lnerr{i}'for i in range(self.nerr)]+(['lnamp','lnrho']if self.gp else[])
        self.ndim=len(self.pnames)
        self.maxdt=.42*h.d
        self.calc=[]
        dt=np.hstack([np.full(w.n,w.dt)for w in ws])
        # Batch exposures of comparable cadence for numerical integration.
        self.aa=(self.cy[self.ix]-self.lo)/(self.hi-self.lo)
        for val in np.unique(dt):
            inds=np.flatnonzero((dt==val)&(abs(self.x)<1.36*h.d))
            nexp=max(3,int(round(val*1440./1.4))|1)
            self.calc.append((inds,self.x[inds],self.aa[inds],val,nexp))
        self.a_ref=max(50.,h.rate*.17)
    def decode(self,v):
        left,right=v[:2]
        dp=(right-left)/(self.hi-self.lo)
        return self.h.e+left-self.lo*dp,self.h.p+dp
    def model(self,z):
        l,r,k,b,D,u,v=z[:7]
        p=self.h.p+(r-l)/(self.hi-self.lo)
        m=np.zeros_like(self.x)
        for i,x,ratio,dt,n in self.calc:
            m[i]=transit(x-(l+(r-l)*ratio),p,k,b,D,u,v,exp=dt,n=n)
        return m
    def lnprior(self,z):
        a,b,k,imp,d,u,v=z[:7]
        if not (abs(a)<self.maxdt and abs(b)<self.maxdt and .0003<k<.14 and 0.<imp<1.+k and .48*self.h.d<d<1.80*self.h.d
                    and 0.<u and u+v<1. and u+2.*v>0.):return -np.inf
        err=z[7:7+self.nerr]
        if any(abs(err)>1.2):return -np.inf
        val=-.5*((u-self.h.u)**2+(v-self.h.v)**2)/.085**2-.5*(err@err)/.18**2-np.log(d/self.h.d)
        if self.gp:
            la,lr=z[-2:]
            if not (np.log(.4)<la<np.log(8500.) and np.log(.009)<lr<np.log(1.0)):return -np.inf
            val-=.5*((la-np.log(self.a_ref))/1.24)**2+.5*((lr-np.log(.125))/1.06)**2
        return val
    def logp(self,z):
        q=self.lnprior(z)
        if not np.isfinite(q):return -np.inf
        res=self.y-self.model(z)
        return q+self.likelihood(res,z[7:7+self.nerr],z[-2:]if self.gp else None)
    def initialize(self,nwalk,rng):
        pts=[];h=self.h
        while len(pts)<nwalk:
            v=[rng.normal(0,.042*h.d),rng.normal(0,.042*h.d),max(.001,np.sqrt(abs(h.rate)*1.e-6)*rng.normal(1,.08)),
               rng.uniform(.12,.91),h.d*rng.normal(1.09,.08),rng.normal(h.u,.048),rng.normal(h.v,.049)]
            v.extend(rng.normal(.035,.048,self.nerr))
            if self.gp:v.extend([rng.normal(np.log(self.a_ref),.7),rng.normal(np.log(.125),.65)])
            z=np.array(v)
            if np.isfinite(self.logp(z)):pts.append(z)
        return np.array(pts)
    def summarize(self,X):
        z=pd.DataFrame(X,columns=self.pnames)
        z['epoch'],z['period']=self.decode(X.T)
        z['t_anchor']=z.epoch+z.period*int(round(np.median(self.cy)))
        z['hours']=z.days*24.
        f=np.maximum(0.,(1.-z.k)**2-z.b**2)/((1.+z.k)**2-z.b**2)
        z['t23']=24.*z.period/np.pi*np.arcsin(np.sqrt(f)*np.sin(np.pi*z.days/z.period))
        z['ingress']=30.*(z.hours-z.t23)
        import batman
        # Evaluate single-epoch depth in vectorized groups where feasible.
        z['depth']=np.fromiter((1.e6*(1.-batman._quadratic_ld._quadratic_ld(np.array([b]),k,u,v,1)[0])for k,b,u,v in zip(z.k,z.b,z.u,z.v)),dtype=float,count=len(z))
        z['ars']=np.sqrt(z.b**2+((1.+z.k)**2-z.b**2)/np.sin(np.pi*z.days/z.period)**2)
        z['rho']=(z.ars/4.20832)**3/z.period**2
        return z
def key(t,name,seed):return F/f'{t}_{name}_{seed}.parquet'
def fit(t,name='main',seed=9041,steps=2000,burn=850,nwalk=36,thin=5):
    f=key(t,name,seed)
    if f.exists():return
    obj=Physical(t,name)
    rng=np.random.default_rng(seed);np.random.seed(seed)
    u=obj.initialize(nwalk,rng)
    timer=time.monotonic()
    s=emcee.EnsembleSampler(nwalk,obj.ndim,obj.logp,moves=[(emcee.moves.StretchMove(a=2.0),.80),(emcee.moves.DEMove(),.20)])
    print(t,name,seed,'visits',len(obj.s),'points',len(obj.y),'dim',obj.ndim,'starting',time.strftime('%H:%M:%S',time.gmtime()),flush=True)
    for _ in s.sample(u,iterations=steps,progress=False):
        if s.iteration in [40,200,800,steps]:print(t,name,seed,s.iteration,'elapsed',round(time.monotonic()-timer,1),round(s.get_log_prob()[-1].max(),3),flush=True)
    a=s.get_chain(discard=burn,thin=thin,flat=True)
    d=obj.summarize(a)
    d['posterior']=s.get_log_prob(discard=burn,thin=thin,flat=True)
    d['ensemble']=seed;d['i']=np.arange(len(a))//nwalk;d['walker']=np.arange(len(a))%nwalk
    d.to_parquet(f.with_suffix('.part'),index=False);f.with_suffix('.part').replace(f)
    print(t,name,seed,'accept',np.round(np.mean(s.acceptance_fraction),3),'med',d[['epoch','period','k','b','depth','hours','rho']].median().round(7).tolist(),flush=True)
def readdraw(t,name='main'):
    fs=[f for f in F.glob(str(t)+'_'+name+'_*.parquet')if f.stem.rsplit('_',1)[0]==str(t)+'_'+name]
    return pd.concat([pd.read_parquet(p)for p in sorted(fs)],ignore_index=True)
if __name__=='__main__':
    for spec in sys.argv[1:]:
        t,name,seed,*extra=spec.split(':')
        fit(int(t),name,int(seed),*map(int,extra))

