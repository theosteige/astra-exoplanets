"""TIC 197591675 pretest in the three discovery visits only.
Fit physical transit parameters independent of any other photometry.
"""
from sparse_follow import *
from hip_host_evidence import Visits,RE,AR,ndtri,betaincinv,trunc
from hip_auxlikelihood import grid,projector
from scipy.special import logsumexp,softmax
from types import SimpleNamespace
from math import pi,sin,log,exp
from scipy.stats import qmc
import dynesty
TIC=197591675
T0=1347.2147427386988;PR=39.8652570263939;TOT=.11094227372836891
CYC={1:0,105:72,106:73}
test_cycles={28:18,68:46,95:64}
OUT=Path('results/tic197591675')
OUT.mkdir(exist_ok=True,parents=True)
def observed(tag='pdc',sectors=CYC,span=.65):
    rows=[]
    for sec,cy in sectors.items():
        a=local(TIC,sec)
        mid=T0+PR*cy
        t=a['TIME'];f='SAP_FLUX' if tag.startswith('sap')else 'PDCSAP_FLUX'
        y=a[f];e=a[f+'_ERR']
        ok=(abs(t-mid)<span)&np.isfinite(t+y+e)&(e>0)&(y>0)&(a['QUALITY']==0)
        med=np.median(y[ok])
        h=json.loads(cache(TIC,sec).with_suffix('.json').read_text())
        frac=h['CROWDSAP']if f=='SAP_FLUX' else 1.
        assert ok.sum()>150
        rows.append(SimpleNamespace(n=ok.sum(),t=t[ok],cy=cy,x=t[ok]-mid,sec=sec,ap=tag,
             exptime=1/720.,y=(y[ok]/med-1.)*1.e6/frac,s2=(e[ok]/med*1.e6/frac)**2))
    def vec(name):return np.concatenate([getattr(s,name)for s in rows])
    x=vec('x')
    return SimpleNamespace(P0=PR,E0=T0,s=rows,x=x,cy=np.concatenate([np.full(s.n,s.cy)for s in rows]),
           y=vec('y'),s2=vec('s2'),X=np.c_[np.ones(len(x)),x],sec=list(sectors))
class Run:
    def __init__(self,name):
        self.name=name;self.w=Visits('tic197',ns=3,record=observed(name))
        self.off=-round((np.log(np.sqrt(self.w.o.s2))+.5).sum(),-1)
        self.names='epoch period k ib e om M R u v la lr ls1 ls105 ls106'.split()
        self.ndim=len(self.names);self.circ='circ'in name
    def pt(self,u):
        x=u.copy()
        # Independent offsets of the putative first and last transits,
        # corresponding to only a local neighborhood within the selected peak.
        x[0]=T0+(u[0]-.5)*.18
        x[1]=PR+.18*(u[1]-u[0])/73.
        x[2]=.0005+.1095*u[2]
        x[4]=0. if self.circ else betaincinv(.867,3.03,u[4]);x[5]=2*pi*u[5]
        z=ndtri(u*.9999998+1.e-7)
        x[6]=.62+.0806364*z[6];x[7]=.603452+.065608*z[7]
        x[8]=.365+.09*z[8];x[9]=.26+.09*z[9]
        x[10]=trunc(u[10],log(360.),1.6,-2.,10.)
        x[11]=log(.0125)*(1.-u[11])
        x[12:]=.15*z[12:]
        return x
    def like(self,x):
        t,p,k,ib,e,om,m,r,u,v,la,lr=x[:12]
        a=AR*(m*p*p)**(1./3.)/r;b=(1.+k)*ib
        if min(u,u+2*v,1.-u-v)<0. or a*(1.-e)<1.+k:return -1.e35
        geo=(1.+k)/a*(1.+e*sin(om))/(1.-e*e)
        y=self.w.curve(t,p,k,b,a,e,om,u,v)
        l=self.w.ll(y,x[12:],exp(la),exp(lr))
        return l-self.off+log(geo)
def shape(d):
    e=d.e;k=d.k
    a=AR*np.cbrt(d.M*d.period**2)/d.R;b=(1.+k)*d.ib
    w=1.+e*np.sin(d.om)
    ci=b/a*w/(1.-e**2)
    dur=d.period/np.pi*np.arcsin(np.sqrt(np.maximum(0.,(1.+k)**2-b**2))/(a*np.sqrt(1.-ci*ci)))*np.sqrt(1.-e**2)/w
    return d.assign(b=b,a=a,Rp=d.k*d.R/RE,dur=dur*24.,amp=np.exp(d.la),rho=np.exp(d.lr),
         **{f'T{s}':d.epoch+d.period*n for s,n in {**CYC,**test_cycles}.items()})
def fit(name,seed,nlive=350):
    h=Run(name);f=OUT/f'{name}_{seed}'
    if f.with_suffix('.json').exists():return
    print('start',name,h.w.n,h.off,flush=True)
    sam=dynesty.NestedSampler(h.like,h.pt,h.ndim,nlive=nlive,sample='rwalk',bound='multi',walks=36,bootstrap=0,rstate=np.random.default_rng(seed))
    t0=time.monotonic()
    def monitor(s,it,ncall,*args,**kw):
        if it%nlive==0:print('step',name,it,ncall,round(time.monotonic()-t0,2),round(s.logz,3),round(s.delta_logz,3),flush=True)
    sam.run_nested(dlogz=.06,print_func=monitor)
    r=sam.results
    tab=shape(pd.DataFrame(r.samples,columns=h.names)).assign(logwt=r.logwt,loglike=r.logl)
    tab.to_parquet(f.with_suffix('.parquet'),index=False)
    f.with_suffix('.json').write_text(json.dumps(dict(name=name,seed=seed,nlive=nlive,logz=r.logz[-1],err=r.logzerr[-1],offset=h.off,ncall=int(r.ncall.sum()),elapsed=time.monotonic()-t0,version=dynesty.__version__),indent=1))
    print('done',name,flush=True)
def summary(d):
    rows=[]
    w=softmax(d.logwt.to_numpy());print('N',len(d),'ess',round(1./(w@w),2))
    for name in d:
        v=d[name].to_numpy();i=np.argsort(v);p=w[i]
        y=np.interp([.025,.16,.5,.84,.975],np.cumsum(p)-.5*p,v[i])
        rows.append(dict(param=name,med=y[2],minus=y[2]-y[1],plus=y[3]-y[2],lo=y[0],hi=y[4]))
    return pd.DataFrame(rows)
def read(tag='pdc'):
    files=sorted(OUT.glob(tag+'_*.parquet'))
    items=[pd.read_parquet(p) for p in files if p.stem.rsplit('_',1)[0]==tag]
    return pd.concat(items,ignore_index=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        tag,sd,n=arg.split(':')
        if int(sd)>0:fit(tag,int(sd),int(n))
        ss=summary(read(tag));ss.to_csv(OUT/f'{tag}_summary.csv',index=False)
        print(ss[ss.param.isin('period epoch k dur b Rp amp rho T28 T68 T95 T105 T106'.split())].round(6).to_string(index=False))

