"""Fit the TOI-2493 sequence independently of HIP 8152 using the shared visit model.
The default 'train' fit is just the first three two-minute events. The S110
sensitivities share no S110 exposures with any other event.
"""
from toi2493_alias import *
from hip_visit_kernel import Visits
from hip_host_evidence import AR,RE,trunc
from scipy.special import ndtri,betaincinv
from astropy.constants import R_sun,au
from types import SimpleNamespace
import dynesty
from math import log,sqrt,pi,exp,sin
import time
from scipy.optimize import brentq
CYCLES={33:0,98:23,107:26,110:27}
EPOCH=TREF+26*P
FITS=out/'fit'
FITS.mkdir(exist_ok=True)
def makeobs(secs,kind='pdc',ffi='plane2',span=.95):
    segs=[]
    for sec in secs:
        cy=CYCLES[sec]-26
        a=series(sec,kind,ffi)
        tmid=EPOCH+cy*P
        d=a[(abs(a.time-tmid)<span)]
        t=d.time.to_numpy()
        y=d.y.to_numpy();ref=np.median(y);e=d.unc.to_numpy()/ref*1e6
        if sec==110:e[:]=mad1(y/ref*1e6)
        y=(y/ref-1.)*1e6
        segs.append(SimpleNamespace(n=len(t),t=t,x=t-tmid,y=y,s2=e**2,cy=cy,sec=sec,
            ap='ffi' if sec==110 else kind,exptime=(1./432. if sec==110 else 1./720.)))
    def vec(k):return np.concatenate([getattr(s,k) for s in segs])
    x=vec('x')
    return SimpleNamespace(P0=P,E0=EPOCH,s=segs,x=x,cy=np.concatenate([np.full(s.n,s.cy) for s in segs]),s2=vec('s2'),y=vec('y'),X=np.c_[np.ones(len(x)),x])
def prior(x):return ndtri(1.e-7+.9999998*x)
class Fit:
    def __init__(self,branch='train',ns=5):
        self.tag=branch
        self.base=branch.split('-')[0]
        self.fixed='circ' in branch
        self.spec='spec' in branch
        self.ns=ns
        o=makeobs([33,98,107],kind='sap' if self.base=='sap' else 'pdc',span=.72 if 'short' in branch else .95)
        self.w=Visits('toi2493',ns=ns,record=o)
        self.extra=None
        if self.base not in ['train','sap']:
            f=makeobs([110],ffi=self.base,span=.72 if 'short' in branch else .95)
            self.extra=Visits('toi2493',ns=ns,record=f)
        self.names=['T','period','k','bi','e','om','M','R','u','v','la','lr','ls33','ls98','ls107']
        if self.extra:self.names+=['la2','lr2','ls110']
        self.ndim=len(self.names)
        self.offset=-(self.w.n+(self.extra.n if self.extra else 0))*8.10
    def pt(self,x):
        z=x.copy()
        z[0]=EPOCH+.18*(x[0]-.5)
        z[1]=P+.012*(x[1]-.5)
        z[2]=.004+.106*x[2]
        z[4]=0. if self.fixed else betaincinv(.867,3.03,x[4]);z[5]=2*pi*x[5]
        q=prior(x)
        z[6]=.66+.07615*q[6] if not self.spec else .66+.041*q[6]
        z[7]=.652251+.05859*q[7] if not self.spec else .65+.039*q[7]
        z[8]=.409+.09*q[8];z[9]=.234+.09*q[9]
        z[10]=trunc(x[10],log(200.),1.35,-2.,9.)
        z[11]=log(.013)*(1.-x[11])
        z[12:15]=.13*q[12:15]
        if self.extra:
            z[15]=trunc(x[15],log(600.),1.6,-2.,10.4)
            z[16]=log(.013)*(1.-x[16])+.5*x[16]
            z[17]=.16*q[17]
        return z
    def loglike(self,z):
        t,p,k,bi,e,om,m,r,u,v,la,lr=z[:12]
        a=AR*(m*p*p)**(1./3.)/r
        b=bi*(1.+k)
        if min(u,u+2*v,1.-u-v)<0 or a*(1.-e)<1.+k:return -1.e35
        prob=(1.+k)/a*(1.+e*sin(om))/(1.-e*e)
        curve=(t,p,k,b,a,e,om,u,v)
        val=self.w.ll(self.w.curve(*curve),z[12:15],exp(la),exp(lr))
        if self.extra:
            val+=self.extra.ll(self.extra.curve(*curve),z[17:18],exp(z[15]),exp(z[16]))
        return val-self.offset+log(prob)
def shape(d):
    a=AR*np.cbrt(d.M*d.period**2)/d.R
    k,b=d.k,(1.+d.k)*d.bi
    e,om=d.e,d.om
    term=1.+e*np.sin(om)
    ci=b/a*term/(1.-e**2)
    si=np.sqrt(1.-ci**2)
    def dur(sign):return 24*d.period/pi*np.arcsin(np.minimum(1.,np.sqrt(np.maximum(0.,(1.+sign*k)**2-b**2))/a/si))*np.sqrt(1.-e**2)/term
    au_d=a*d.R*(R_sun/au).value
    return d.assign(aR=a,b=b,au=au_d,Rp=d.R*k/RE,dur=dur(1),ingress=30*(dur(1)-dur(-1)),T0=d['T']-26*d.period,next_T=d['T']+2*d.period,
       ae=np.exp(d.la),rho=np.exp(d.lr),inc=np.degrees(np.arccos(ci)),density=d.M/d.R**3,geo=(1.+k)/a*term/(1.-e*e))
def run(tag,seed=311380,nlive=375,ns=5,walks=36):
    f=FITS/f'{tag}_{seed}_{nlive}'
    if f.with_suffix('.json').exists():return
    obj=Fit(tag,ns)
    print('fit',tag,'nw',obj.w.n,obj.extra.n if obj.extra else 0,flush=True)
    tic=time.monotonic()
    sampler=dynesty.NestedSampler(obj.loglike,obj.pt,obj.ndim,nlive=nlive,sample='rwalk',walks=walks,
        bound='multi',bootstrap=0,rstate=np.random.default_rng(seed))
    def progress(r,it,n,*args,**kw):
        if it%nlive==0:print(tag,it,n,round(time.monotonic()-tic,1),round(r.logz,3),round(r.delta_logz,4),flush=True)
    sampler.run_nested(dlogz=.053,print_func=progress)
    d=sampler.results
    rows=shape(pd.DataFrame(d.samples,columns=obj.names)).assign(loglike=d.logl,logwt=d.logwt)
    rows.to_parquet(f.with_suffix('.parquet'),index=False)
    record=dict(branch=tag,seed=seed,nlive=nlive,ns=ns,walks=walks,offset=obj.offset,totaltime=time.monotonic()-tic,
                logZ=d.logz[-1],err=d.logzerr[-1],version=dynesty.__version__,ncall=int(d.ncall.sum()))
    f.with_suffix('.json').write_text(json.dumps(record,indent=2))
    print('DONE',record,flush=True)
def summary(tag,show=False):
    g=sorted(FITS.glob(tag+'_*.json'))
    if not g:return
    d=pd.concat([pd.read_parquet(p.with_suffix('.parquet')) for p in g],ignore_index=True)
    w=softmax(d.logwt.to_numpy())
    table=[]
    for col in d:
        x=d[col].to_numpy()
        j=np.argsort(x)
        c=np.cumsum(w[j])-.5*w[j]
        t=np.interp([.025,.16,.5,.84,.975],c,x[j])
        table.append(dict(tag=tag,param=col,median=t[2],minus=t[2]-t[1],plus=t[3]-t[2],p025=t[0],p975=t[4]))
    a=pd.DataFrame(table)
    a.to_csv(out/f'{tag}_posterior.csv',index=False)
    if show:
        print('ess',1./sum(w**2),'graze',w[d.b+d.k>1].sum())
        print(a[a.param.isin(['period','T','k','b','dur','Rp','R','M','e','ae','T0','next_T'])].round(7).to_string(index=False))
    return d,w,a.set_index('param')
def check():
    for tag in ['train','plane2']:
        z=Fit(tag)
        u=np.ones(z.ndim)*.5
        u[2]=.315;u[3]=.27;u[5]=.75
        v=z.pt(u);t,p,k,bi,e,om,m,r,ld1,ld2,la,lr=v[:12]
        a=AR*(m*p*p)**(1./3.)/r;b=bi*(1.+k)
        print(tag,z.loglike(v),shape(pd.DataFrame([v],columns=z.names))[['dur','ingress','b','aR','Rp']].to_dict('records'))
        for w in [z.w,z.extra]:
            if not w:continue
            resid=w.curve(t,p,k,b,a,e,om,ld1,ld2)
            old=w.dense(resid,np.zeros(w.nw),200.,.24)
            new=w.ll(resid,np.zeros(w.nw),200.,.24)
            print('visit',w.nw,old-new,flush=True)
            assert abs(old-new)<1.e-6
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='check':check()
        elif ':' not in arg:summary(arg,True)
        else:
            lab,*p=arg.split(':')
            run(lab,*map(int,p));summary(lab,True)
