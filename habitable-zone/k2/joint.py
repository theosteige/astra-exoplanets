"""Local transit inference for discovery-only campaigns. K2SFF timestamps in BKJD."""
from search import *
from scipy.special import log_ndtr
from scipy.stats import qmc
from scipy.linalg import cho_factor,cho_solve
import math
def shape(dt,D,ramp=.13):
 # Convolution of a symmetric trapezoid with one K2 long-cadence exposure.
 def integral(x):
  # dimensionless cumulative area, stable on either side of egress
  x=np.clip(x+.5,0,1)
  return .5/ramp*(np.minimum(x,ramp)**2-np.maximum(x+ramp-1.,0.)**2)+np.maximum(x-ramp,0.)
 return (integral((dt+.5*CAD)/D)-integral((dt-.5*CAD)/D))*D/CAD
def win(t,y,sig,c,D,degree=2,bound=2.85):
 radius=max(.16,D*bound)
 sl=slice(*np.searchsorted(t,[c-radius,c+radius]))
 x=t[sl]-c;z=y[sl].copy();z-=np.median(z)
 outer=(abs(x)>.83*D+.20*CAD)
 if min(np.sum(outer&(x>0)),np.sum(outer&(x<0)))<4:return
 if shape(x,D).sum()*CAD/D<.30:return
 b=np.vander(x/radius,degree+1,increasing=True)
 keep=outer.copy()
 for _ in range(3):
  beta=np.linalg.lstsq(b[keep],z[keep],rcond=None)[0]
  v=z-b@beta
  sd=max(sig,mad(v[keep]))
  keep=outer&(abs(v)<5*sd)
  if keep.sum()<degree+3:return
 nrej=np.sum(outer&~keep)
 k=keep|~outer
 x,z,b,v=x[k],z[k],b[k],v[k]
 if min(np.sum(x<-.68*D),np.sum(x>.68*D))<3:return
 # Empirical correlated floor from both off-event wings, constrained to >= zero.
 # Fits below must be stress-tested against baseline order and aperture before use.
 white=max(sig,mad(np.diff(v))*.55)
 red=max(0.,sd*sd-white*white)**.5
 V=np.exp(-abs(x[:,None]-x[None,:])/max(.025,.40*D))*red**2+np.eye(len(x))*white**2
 Q=cho_solve(cho_factor(V,check_finite=False),np.eye(len(x)),check_finite=False)
 qb=Q@b;K=Q-qb@np.linalg.solve(b.T@qb,qb.T)
 return SimpleNamespace(x=x,y=z,v=v,red=red,sig=white,K=K,ky=K@z,c=c,D=D,reject=nrej)
def windows(r,v,degree=2,bound=2.85,use_clean=False):
 P,e,D=v['period'],v['first'],v['duration']
 n=int(round((v['last']-e)/P));a=[];sources=[]
 for campaign,t,y,q in raw(r):
  sources.append({k:q[k]for k in ['epic','camp','sha256','url','size']})
  t,y=masked(r,t,y)
  if len(y)<200:continue
  m=prep(t,y)
  if not m:continue
  sig=m[2]
  if use_clean:y=m[1]
  for cycle in range(math.ceil((t[0]-e-.5*D)/P),math.floor((t[-1]-e+.5*D)/P)+1):
   c=e+cycle*P
   l=win(t,y,sig,c,D,degree,bound)
   if l:
    l.camp=campaign;l.j=cycle;l.frac=cycle/max(n,1)
    a.append(l)
 return a,sources
def evaluate(w,D,sgn,params):
 # params are first and last shifts as fractions of nominal duration,
 # log duration relative to trial, and fractional ingress.
 A=np.zeros(len(params));B=A.copy()
 a,b,logd,g=params.T
 d=D*np.exp(logd)
 for l in w:
  x=D*((1-l.frac)*a+l.frac*b)
  f=shape(l.x[None,:]-x[:,None],d[:,None],g[:,None])
  A+=np.einsum('ij,ij->i',f,f@l.K)
  B-=sgn*(f@l.ky)
 # Marginalized common depth, half-normal prior with scale 10000 ppm.
 A+=1.e-8
 z=B/np.sqrt(A)
 return .5*z*z+log_ndtr(z)-.5*np.log(A),B/A,1/np.sqrt(A)
def diagnostics(l,e,p,d,g,sgn=1):
 tc=e+p*l.j
 t=shape(l.x+l.c-tc,d,g)
 info=t@l.K@t
 if info<=1e-16:return
 sig=info**-.5;delta=-sgn*t@l.ky/info
 model=sgn*l.y+delta*t
 chi=max(0.,model@l.K@model)/(len(model)-4)
 intr=t>.08;signal=-l.v*sgn*t
 return dict(campaign=l.camp,cycle=l.j,tc=tc,support=float(t.sum()*CAD/d),n=int(intr.sum()),depth=float(delta),err=float(sig),z=float(delta/sig),red=float(l.red),white=float(l.sig),chi=float(chi),rejected=int(l.reject),
   peakshare=float(np.max(signal,initial=0.)/max(1.,np.maximum(signal,0.).sum())),contrast=float(np.median((-sgn*l.v)[intr])if intr.any()else 0))
def stats(w,v):
 out=[]
 for l in w:
  z=diagnostics(l,v['first'],v['period'],v['duration'],.13,v['sign'])
  if z is not None:out.append(z)
 if len(out)<2:return {},out
 depths=np.array([z['depth']for z in out]);wei=np.array([z['err']**-2 for z in out])
 zz=depths*np.sqrt(wei);d=wei@depths/wei.sum()
 i=np.argmax(zz);k=np.arange(len(out))!=i
 return dict(n=len(out),z=d*np.sqrt(wei.sum()),depth=d,drop=wei[k]@depths[k]/np.sqrt(wei[k].sum()),chi=wei@((depths-d)**2)/(len(out)-1),rms=np.sqrt(np.mean([min(400,z['chi'])for z in out])),worst=min(zz),maxz=max(zz),maxshare=max(z['peakshare']for z in out),sign_ok=sum(z['contrast']>0. for z in out),cov=np.mean([z['support']for z in out])),out
def fit(r,v,K=4096,draws=256,clean=False):
 """Approximate posterior at one integer cycle hypothesis, conditional on the signal."""
 w,files=windows(r,v,use_clean=clean)
 if len(w)<2:raise ValueError('insufficient local coverage')
 sg=v['sign'];D=v['duration'];b=v['first'];N=int(round((v['last']-b)/v['period']))
 assert N>=1
 seed=r.epic+int(v['rank'])*101+(sg+1)*50021+N
 rng=np.random.default_rng(seed)
 l=np.array([-.54,-.54,np.log(.65),.060]);h=np.array([.54,.54,np.log(1.54),.29])
 loguni=-np.log(h-l).sum()
 def uniform(n,seed):return l+(h-l)*qmc.Sobol(4,scramble=True,seed=seed).random_base2(int(np.log2(n)))
 def normlog(x):
  q=np.exp(x-np.max(x));return q/q.sum()
 init=uniform(K,seed);a,_,_=evaluate(w,D,sg,init)
 for temp in [max(2.,.012*max(a)),1.3]:
  p=normlog(a/temp)if temp>1.5 else normlog(a/temp-lq)
  mu=p@init
  C=(init-mu).T@(p[:,None]*(init-mu))+np.diag(np.array([.008,.008,.025,.013])**2)
  C*=2.15
  prop=rng.multivariate_normal(mu,C,K)
  prior=uniform(K//4,seed+int(temp*31))
  u=np.vstack([prior,prop])
  u=u[((u>=l)&(u<=h)).all(axis=1)]
  # Gaussian proposal mixture. Discarding out-of-support points produces a common constant.
  logq=-.5*np.sum(((u-mu)@np.linalg.inv(C))*(u-mu),axis=1)-.5*np.linalg.slogdet(C)[1]-2*np.log(2*np.pi)
  lq=np.logaddexp(loguni+np.log(.2),logq+np.log(.8))
  init=u;a,dep,sd=evaluate(w,D,sg,u)
 weights=normlog(a-lq);ess=1/(weights@weights)
 ind=np.searchsorted(np.cumsum(weights),(np.arange(draws)+rng.random())/draws)
 post=init[ind];a0=b+post[:,0]*D;P=v['period']+(post[:,1]-post[:,0])*D/N
 depth=dep[ind]+rng.normal(size=draws)*sd[ind]
 bad=depth<0
 while bad.any():
  depth[bad]=dep[ind[bad]]+rng.normal(size=bad.sum())*sd[ind[bad]]
  bad=depth<0
 vals=np.stack((a0,P,D*np.exp(post[:,2]),post[:,3],depth),axis=1)
 mid=np.median(vals,axis=0)
 ev=[diagnostics(q,*mid[:4],sg)for q in w]
 s=dict(ess=float(ess),cycles=int(N),files=files,ppv=np.quantile(vals,[.025,.16,.50,.84,.975],axis=0).T.tolist(),events=ev)
 return vals,s
if __name__=='__main__':
 from shortlist import *
 for v in csv.DictReader((OUT/'positive.csv').open()):
  r=sample()[int(v['epic'])]
  if not r.test or v['found']!='True':continue
  rec={k:float(v[k])for k in 'period epoch first last duration sign rank'.split()};rec['sign']=1
  t=time.monotonic()
  vals,s=fit(r,rec)
  print(v['name'],round(time.monotonic()-t,1),'sec',round(s['ess']),np.median(vals,axis=0).round(7),np.std(vals,axis=0).round(7),flush=True)
