"""EPIC 212609826 preregistered C17 change in predictive log likelihood.

All parameters of the transit model are from C6. No timing refinement uses C17.
The blind stellar filter has the same form at every phase. Positive values are
losses of light. The score is a recovery statistic, not a planet probability.
"""
import numpy as np
from scipy.special import logsumexp
from joint import CAD,mad,shape
from stellar_stress import predict
from rotation_alias import E,PATH,trial,rotate,comparison,forecast,input_data
PROT=.44344162
def discovery():
 v=trial();assert v['sign']==1
 for tag,c,t,y,_ in input_data(E):
  if tag!='PDCSAP_FLUX':continue
  assert c==6 and min(t)>2384. and max(t)<2464.
  p=rotate(t,y,v)
  draws,ess=forecast(comparison(t,y,p,v,0)[True],v)
  assert draws.shape==(1024,5) and ess>1000
  return draws
 raise RuntimeError('missing C6')
def filter_series(t,y):
 # All 0.25 d bins use a local fit over ±3 d, with the bin and its
 # immediate wings held out. No dependence on any transit ephemeris.
 assert np.all(np.diff(t)>.0185)
 z=np.full_like(t,np.nan);se=z.copy()
 for c in np.arange(np.floor(min(t)*4.)/4.+.125,max(t)+.125,.25):
  k=(t>=c-.125)&(t<c+.125)
  if not k.any():continue
  try:u,r=predict(t,y,t[k],c,PROT,5,3.,abs(t-c)<.25)
  except (ValueError,np.linalg.LinAlgError):continue
  z[k]=y[k]-u;se[k]=r
 keep=np.isfinite(z)&np.isfinite(se)&(se>0)
 if keep.sum()<100:raise ValueError('insufficient cadence coverage')
 t,z,se=t[keep],z[keep],se[keep]
 floor=max(200.,mad(z),mad(np.diff(z)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
 se=np.maximum(se,floor)
 return t,np.clip(z/se,-6.,6.),se
def moments(data,draws,offsets):
 # The predicted model can overlap at most four exposures across the
 # full prior support. Extra centers account for phase controls at the edges.
 t,z,se=data
 e,p,d,g,h=draws.T;cycles=np.arange(53,59)
 assert np.all((d+CAD)*.5<2.*.0185)
 tc=e[:,None]+p[:,None]*cycles[None,:]
 centers=offsets[:,None,None]+tc[None,:,:]
 i=np.searchsorted(t,centers)
 a,b,s=[np.zeros_like(centers) for _ in range(3)]
 for k in [-2,-1,0,1]:
  idx=np.clip(i+k,0,len(t)-1)
  f=shape(t[idx]-centers,d[None,:,None],g[None,:,None])*((i+k>=0)&(i+k<len(t)))
  s+=f
  q=f/se[idx]
  a+=q*q;b-=q*z[idx]
 return a,b,s*CAD/d[None,:,None]
def contribution(a,b,h):
 Q=a.sum(-1);B=b.sum(-1)
 return B*h[None,:]-.5*Q*h[None,:]**2
def profile(data,draws):
 h=draws[:,-1];p=np.median(draws[:,1])
 offsets=p*np.arange(-440,441)/881.
 keep=np.abs(offsets)>.5
 controls=offsets[keep]
 logls=[]
 for ix in range(0,len(controls),32):
  a,b,_=moments(data,draws,controls[ix:ix+32])
  logls.append(np.column_stack([logsumexp(contribution(a,sg*b,h),axis=1)-np.log(len(h))for sg in [1.,-1.]]))
 return np.vstack(logls)
def assess(data,draws,polarity=1):
 a,b,s=moments(data,draws,np.zeros(1));h=draws[:,-1]
 ll=contribution(a,polarity*b,h)[0];n=int(np.argmax(ll))
 u=draws[n];A=a[0,n];B=b[0,n]*polarity;S=s[0,n];coverage=S>=.35
 Q=A.sum();D=B.sum();z=D/np.sqrt(max(Q,1.e-24));depth=D/max(Q,1.e-24)
 terms=B/np.sqrt(np.maximum(A,1.e-24))
 best=np.argmax(terms);leave=np.arange(len(A))!=best
 drop=B[leave].sum()/np.sqrt(max(A[leave].sum(),1.e-24))
 chi=np.sum((B[coverage]-A[coverage]*depth)**2/np.maximum(A[coverage],1.e-24))/max(1,int(coverage.sum())-1)
 events=[dict(cycle=j,tc=float(u[0]+j*u[1]),coverage=float(si),z=float(bi/np.sqrt(ai)),ppm=float(bi/ai),err=float(1./np.sqrt(ai)))
          for j,ai,bi,si in zip(range(53,59),A,B,S) if ai>1.e-18]
 return dict(log_predictive=float(logsumexp(ll)-np.log(len(ll))),sample=n,parameters=list(map(float,u)),z=float(z),
             drop=float(drop),depth=float(depth),ratio=float(depth/np.median(h)),covered=int(coverage.sum()),
             positive=int(np.sum(coverage&(terms>0.))),chi=float(chi),events=events)
def evaluate(data,draws):
 pos=assess(data,draws);neg=assess(data,draws,-1)
 controls=profile(data,draws)
 for ix,entry in enumerate([pos,neg]):
  v=entry['log_predictive'];x=controls[:,ix]
  entry['n_control']=len(x);entry['phase_rank']=float((1.+np.sum(x>=v))/(1.+len(x)))
  entry['phase_max']=float(x.max());entry['phase_median']=float(np.median(x))
  entry['phase_tail']=float(np.quantile(x,.99))
 def gate(a):
  return bool(a['log_predictive']>5. and a['phase_rank']<=.005 and a['z']>=5. and a['drop']>=3.
   and a['covered']>=3 and a['positive']>=3 and a['chi']<=4. and .45<=a['ratio']<=1.65)
 t,z,se=data
 return dict(n=len(t),start=float(t[0]),end=float(t[-1]),median_noise=float(np.median(se)),dip=pos,rise=neg,
  primary_pass=gate(pos)and not gate(neg)and pos['log_predictive']>neg['log_predictive'])
def synthetic(inject=1):
 # Shift discovery times by ~54 cycles and a 4.125 d offset. Remove all
 # true candidate windows. No use of C17 times, quality, flux or pixels.
 from joint import phase
 samples=discovery()
 e,p,d,g,h=np.median(samples,axis=0)
 for label,c,t,y,q in input_data(E):
  if label=='PDCSAP_FLUX':break
 assert c==6
 shift=54*p+4.125;t=t+shift
 k=(t>3347.5)&(t<3414.5)&(abs(phase(t,p,e+shift))>.14)
 t=t[k];y=y[k]-inject*h*shape(phase(t,p,e+.048),d,g)
 return filter_series(t,y),samples
if __name__=='__main__':
 import sys
 data,draws=synthetic(int(sys.argv[1])if len(sys.argv)>1 else 1)
 for sign in [1,-1]:
  v=assess(data,draws,sign)
  print('training injection',sign,v['log_predictive'],v['z'],v['positive'],v['drop'],v['ratio'],v['chi'],flush=True)
 if '--phase' in sys.argv:print(evaluate(data,draws),flush=True)
