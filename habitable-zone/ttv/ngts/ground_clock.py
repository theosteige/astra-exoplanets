"""Local ground-only likelihoods. Conditional on one searched mode, not odds for a planet."""
from stress import *
from scipy.special import logsumexp,ndtr
from scipy.stats import qmc
import math
INDEX=8
TARGET=4.731135910907474
MIRROR=5.0204784310371595
FORECAST=D/'forecast8'
def transit_fn(dt,h,width):
 return sum(center_shape((dt+f*width)*24./h) for f in (-.4,-.2,0.,.2,.4))/5.
def ground():
 st=table(D/'roster.csv')[INDEX-1]
 assert st['tic']=='197642547'and verify()==H
 m,t,f,s=read(st,D/'reduced')
 r=load(D/'dealiased'/(st['key']+'.json'))
 assert r['array']==m['array_sha256']
 curves=[]
 for k,p,sg in [('dip',TARGET,1),('bright',MIRROR,-1)]:
  u=next(v for v in r[k]if abs(v['P']-p)<1.e-10)
  curves.append(dict(P=u['P'],E=u['E'],h=u['D'],sign=sg))
 return st,t,f,s,curves
def windows(t,f,s,P,E,sg,degree):
 for k in range(-40,41):
  center=E+k*P
  choose=(np.abs(t-center)<.192)&(np.floor(t)==np.floor(center))
  x=t[choose]-center;y=-sg*f[choose]
  if len(x)<18:continue
  u=x/.1;X=np.column_stack([u**j for j in range(degree+1)])
  w=1./np.maximum(s[choose],np.median(s)*.55)**2
  for j in range(2):
   cov=np.linalg.inv((X.T*w)@X)
   beta=cov@(X.T@(w*y));res=y-X@beta;z=res*np.sqrt(w)
   if not j:w=w*np.minimum(1.,4./np.maximum(abs(z),1.e-6))
  scale=max(1.,np.sqrt(z@z/(len(z)-degree-1)))
  yield k,x,X,w,cov,res,scale
def fit(t,f,s,mode,degree=1):
 P,E,h0,sg=(mode[k]for k in ('P','E','h','sign'))
 Pwidth=1.5*(h0/24.)/(np.ptp(t)/P*.5)
 u=np.linspace(-Pwidth,Pwidth,241);v=np.linspace(-h0/24.*1.5,h0/24.*1.5,129)
 dt=np.arange(-.116,.1161,1/4800.)
 windows0=list(windows(t,f,s,P,E,sg,degree))
 hours=[.48,.60,.72,.84,.96,1.08]
 prior=np.array([.08,.14,.23,.30,.18,.07])
 matrices=[];stats=[]
 for h,wt in zip(hours,prior):
  A=np.zeros((len(u),len(v)));B=np.zeros_like(A);A0=0.;B0=0.
  floor=mapping(t,f,s,h)[3]
  for k,x,X,w,cov,y,scale in windows0:
   shift=k*u[:,None]+v[None,:];assert np.max(abs(shift))<.116
   # Weighted residualization of both data and transit shape against the
   # same night polynomial with the identical sample selection for any clock.
   H0=transit_fn(x[:,None]-dt[None,:],h,STEP)
   HX=(X.T*w)@H0
   b=np.sum(w[:,None]*H0*H0,axis=0)-np.sum(HX*(cov@HX),axis=0)
   a=(w*y)@H0;b=np.maximum(0.,b)
   vscale=(floor*scale)**2
   A+=np.interp(shift,dt,a)/vscale;B+=np.interp(shift,dt,b)/vscale
  sigma=1./np.sqrt(np.maximum(B,1.e-24));Z=A*sigma;depth=A*sigma**2
  # Uniform positive depth up to 5 percent. The piece at near-zero depth is
  # retained. This is a posterior within the mode, with no detection prior.
  denom=ndtr((50000.-depth)/sigma)-ndtr(-Z)
  lp=.5*Z**2+np.log(sigma*np.maximum(denom,1.e-250)/50000.)+np.log(wt)
  matrices.append(lp);j=np.unravel_index(np.argmax(lp),lp.shape)
  stats.append(dict(hours=h,peak_z=float(Z[j]),peak_depth=float(depth[j]),P=P+u[j[0]],E=E+v[j[1]],inflation=float(floor)))
 cube=np.stack(matrices);weights=np.exp(cube-logsumexp(cube));assert abs(weights.sum()-1.)<1.e-7
 w=weights.sum(axis=0);k=np.unravel_index(np.argmax(w),w.shape)
 m=np.array([np.sum(u*w.sum(axis=1)),np.sum(v*w.sum(axis=0))])
 du=u-m[0];dv=v-m[1]
 C=np.array([[np.sum(du**2*w.sum(axis=1)),np.sum(w*du[:,None]*dv[None,:])],[np.sum(w*du[:,None]*dv[None,:]),np.sum(dv**2*w.sum(axis=0))]])
 local=(abs(du[:,None])<.0004)&(abs(dv[None,:])<.012)
 info=dict(mode=mode,degree=degree,n_nights=len(windows0),peak=dict(P=P+u[k[0]],E=E+v[k[1]]),mean=dict(P=P+m[0],E=E+m[1]),cov=C.tolist(),sig_minutes=[float(z)for z in np.sqrt(np.diag(C))*1440.],widths=stats,weights=weights.sum(axis=(1,2)).tolist(),concentration=float(np.sum(w[local])),edge=float(1-w[8:-8,6:-6].sum()))
 return dict(w=weights,p=P+u,e=E+v,h=np.array(hours)),info
def sample(pdf,n=256):
 w=pdf['w'];a=np.cumsum(w.ravel());a/=a[-1]
 # Deterministic stratification in period first, with the correlated epoch
 # and duration drawn from the same joint mass. No inspection of test data.
 order=np.argsort(np.broadcast_to(pdf['p'][None,:,None],w.shape).ravel(),kind='stable')
 c=np.cumsum(w.ravel()[order]);c/=c[-1]
 ix=order[np.searchsorted(c,(np.arange(n)+.5)/n)];k,i,j=np.unravel_index(ix,w.shape)
 return np.column_stack((pdf['p'][i],pdf['e'][j],pdf['h'][k]))
def run():
 star,t,f,s,modes=ground();out=[]
 for mode in modes:
  for degree in [1,2]:
   pdf,info=fit(t,f,s,mode,degree)
   draws=sample(pdf,1024)
   out.append(dict(info=info,draws=draws.tolist()))
   print(mode['sign'],degree,'sig(P,E) min',np.round(info['sig_minutes'],3),'local',round(info['concentration'],3),'boundary',round(info['edge'],3),'peaks',np.round([u['peak_z']for u in info['widths']],2),'hours mass',np.round(info['weights'],2),flush=True)
 return out
if __name__=='__main__':
 FORECAST.mkdir(exist_ok=True);a=run();p=FORECAST/'posterior.json'
 if p.exists():assert load(p)==a
 else:record(p,a)
