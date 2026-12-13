"""Geometric rejection of diluted transits.

For an assumed fraction of the TESS light in the eclipsed source (in units
of the target light, including throughput), profile out the transit geometry
and the epoch. The foreground body is dark and no larger than the source.
Any light from the foreground object counts as extra dilution. This is a
useful bound for ordinary stellar transits, not a constraint on a small hot
luminous object hidden by a larger one. That case needs an occultation test.
Use the local Matérn likelihood with the nuisance scales held at representative
values, then challenge with optimized covariance. Never treat these likelihood
ratios as independent of TESS statistical validation or as probabilities.
"""
from tic425_eclipses import *
from scipy.optimize import minimize
from scipy.special import softmax
import time
SPACE=HOME/'shapes';SPACE.mkdir(exist_ok=True)
def median(scale,w):
    i=np.argsort(scale)
    return np.interp(.5,np.cumsum(w[i])-.5*w[i],scale[i])
class Profile:
    def __init__(self,sample='pdc',ns=9,alt=False):
        self.v=Visits(sample,ns=ns,record=record(T,1.,sample))
        self.p=self.v.o.P0;self.e=self.v.o.E0
        self.lo=min(self.v.cy);self.hi=max(self.v.cy)
        self.tag=sample
        self.alt=alt
        # Consistent time scales for all strengths of the eclipse
        z=pd.read_parquet(next((HOME/'eclipses').glob(f'*_{sample}_target_multi_*.parquet')))
        w=softmax(z.logwt.to_numpy())
        self.md={k:median(z[k].to_numpy(),w) for k in z if k.startswith('ln')}
        self.sc=[a for a in z if a.startswith('lns')]
        self.n=np.array([self.md['lnA'],self.md['lnrho'],*[self.md[a]for a in self.sc]])
        self.offset=self.v.ll(self.v.o.y,self.n[2:],np.exp(self.n[0]),np.exp(self.n[1]))
    def phys(self,x):
        k,bf,D,l,r=x[:5]
        dp=(r-l)/1440./(self.hi-self.lo)
        p=self.p+dp;e=self.e+l/1440.-self.lo*dp
        b=(1.+k)*bf
        a=np.sqrt(b*b+((1.+k)**2-b*b)/np.sin(pi*D/24./p)**2)
        if self.ld=='variable':
            c,d=x[5:7];u=2.*c*d;v=c*(1.-2.*d)
        elif self.ld=='flat':u=v=0.
        else:u=.46;v=.18
        return e,p,k,b,a,u,v
    def score(self,x,noise=None):
        e,p,k,b,a,u,v=self.phys(x)
        y=self.v.curve(e,p,k,b,a,0.,0.,u,v,self.f)
        n=self.n if noise is None else noise
        return self.v.ll(y,n[2:],np.exp(n[0]),np.exp(n[1]))-self.offset
    def go(self,f,ld,prev=None):
        self.ld=ld;self.f=f
        init=min(.99,(.00117/f)**.5)
        bounds=[(.006,1.),(1.e-4,.965),(1.5,6.),(-38.,38.),(-38.,38.)]
        if ld=='variable':bounds+=[(.0001,1.),(.0001,.9999)]
        x=[]
        for b in [.02,.42,.76]:
            z=np.array([init if b<.6 else min(.999,init*1.2),b,3.47+min(1.15,init*1.6),0.,0.])
            if ld=='variable':z=np.r_[z,.64,.36]
            x.append(z)
        if prev is not None:
            y=prev.copy()
            y[0]=np.clip(y[0]*np.sqrt(self.last/f),.007,.995)
            x.append(y)
        def one(z):
            return minimize(lambda k:-self.score(k),z,method='L-BFGS-B',bounds=bounds,
                options=dict(maxiter=145,ftol=1.e-10,eps=3.e-6))
        results=[one(v)for v in x]
        fit=min(results,key=lambda q:q.fun)
        shift=fit.x.copy();n=self.n.copy()
        if self.alt:
            # Regularize the per-visit error multipliers by the same scale
            # used for the astrophysical grids. Optimize time scale and
            # amplitude on each branch with identical penalties.
            def penalty(n):return .5*((n[0]-np.log(130.))/1.35)**2+.5*np.sum((n[2:]/.15)**2)
            def obj(z):return -self.score(z[:len(shift)],z[len(shift):])+penalty(z[len(shift):])
            cons=bounds+[(-2.,8.),(np.log(.0125),0.)]+[(-.7,.7)]*self.v.nw
            res=minimize(obj,np.r_[shift,n],bounds=cons,method='L-BFGS-B',options=dict(maxiter=220,ftol=1.e-10,eps=3.e-6))
            n=res.x[len(shift):];shift=res.x[:len(shift)]
            ll=-res.fun;ok=res.success
        else:ll=-fit.fun;ok=fit.success
        e,p,k,b,a,u,v=self.phys(shift)
        self.last=f
        return dict(sample=self.tag,ld=ld,noise=self.alt,f=f,logL=ll,ok=ok,k=k,b=b,hours=shift[2],epoch=e,period=p,a=a,
            ld1=u,ld2=v,lnA=n[0],lnrho=n[1],z0=-fit.fun,nfits=len(results),spread=np.ptp([q.fun for q in results])),shift
def profile(sample,ld,alt=False):
    p=Profile(sample,9,alt)
    grid=[1.,.5,.25,.12,.07,.05,.035,.025,.020,.014,.010,.008,.006,.005,.004,.003,.0025,.002,.0017,.0015,.0013,.00115,.001,.0008,.0006,.0004]
    rows=[];x=None
    st=time.monotonic()
    for f in grid:
        z,x=p.go(f,ld,x);rows.append(z)
    a=pd.DataFrame(rows)
    a['loss']=a.logL.max()-a.logL
    a.to_csv(SPACE/f'{sample}_{ld}_{int(alt)}.csv',index=False)
    print(sample,ld,alt,round(time.monotonic()-st,2),a.ok.sum(),[(round(float(r.f),5),round(r.loss,2))for r in a.itertuples() if r.f in (1.,.05,.025,.010,.006,.003,.002,.0015,.001,.0004)],flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:
        a,b,c=tag.split(':')
        profile(a,b,bool(int(c)))
