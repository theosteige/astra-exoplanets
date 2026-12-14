"""Post-test diagnostics only. Do not use these numbers for a second decision.

Reads only discovery rows and the already-released result.json. The release
failed. We compare simple alternative explanations without adjusting a score
or predicting any other observation. Published activity periods are taken from
McQuillan et al. 2013 ApJL 775 L11 and Reinhold et al. 2013 A&A 560 A4.
"""
from forward296 import *
sys.path.insert(0,str(Path('pre296').resolve()))
import scoring as A
from scipy.special import logsumexp
MODES=['base','quality','clean','delete11']
def score(pred):
 obj=load('test296/result.json')
 assert obj['results']['status']=='not recovered' and obj['lock']==digest('pre296/lock.json')
 y,err,mask=A.masks(obj['measurements'])
 ret={}
 for key in ['primary','clean','wide','clock_e','clock_f']:
  sel=mask.get(key,mask['primary']&(A.W==(0 if key=='clock_e'else 1)))
  noise=np.maximum(err[sel],A.FLOOR[sel])**2+8.**2
  result=[]
  for mode in MODES:
   mu,cov=pred[mode]
   c=cov[np.ix_(sel,sel)]+np.diag(noise)
   dy=y[sel]-mu[sel]
   result.append(-.5*(np.linalg.slogdet(c)[1]+len(dy)*np.log(2.*np.pi)+dy@np.linalg.solve(c,dy)))
  ret[key]=float(logsumexp(result)-np.log(len(result)))
 return ret
def kernels(t,u,p,tau,amplitude):
 dt=t[:,None]-u[None,:]
 z=np.cos(2*np.pi*dt/p)
 if tau:z*=np.exp(-.5*(dt/tau)**2)
 return amplitude**2*z
def activity(s,j,p,tau,amplitude):
 o=s.clocks[j];sel=A.W==j-3
 tt=o.t;te=np.array([r['extrapolated_tn']for r in A.S])[sel]
 xt=np.column_stack([np.ones(o.n),o.k-o.k.mean()]);xe=np.column_stack([np.ones(len(te)),A.N[sel]-o.k.mean()])
 y=(o.tobs-np.polyval(o.ref,o.k))*1440.
 ker=lambda a,b:kernels(a,b,p,tau,amplitude)
 K=np.diag(o.noise**2)+ker(tt,tt)
 inv=np.linalg.inv(K);V=np.linalg.inv(xt.T@inv@xt)
 beta=V@(xt.T@inv@y);r=y-xt@beta
 H=ker(te,tt)@inv
 B=xe-H@xt
 mean=xe@beta+H@r+(np.polyval(o.ref,A.N[sel])-A.A[sel])*1440.
 cov=ker(te,te)-H@ker(tt,te)+B@V@B.T
 return mean,cov
def rotation():
 known={k:score({m:(np.array(u['mean']),np.array(u['cov']))for m,u in A.M[k].items()})for k in ['linear','known','a44','a49']}
 assert abs(known['linear']['primary']-load('test296/result.json')['results']['primary']['logL']['linear'])<1e-8
 s={m:System(m)for m in MODES};res=[]
 for p,amp,tau in [(35.60,0.,None)]+[(p,a,t)for p in [35.6,35.856,25.07]for a in [10.,20.,40.]for t in [90.,None]]:
  pred={}
  for m,v in s.items():
   parts=[activity(v,j,p,tau,amp)for j in [3,4]]
   pred[m]=(np.concatenate([z[0]for z in parts]),block_diag(*[z[1]for z in parts]))
  ll=score(pred)
  if amp==0:assert abs(ll['primary']-known['linear']['primary'])<1e-6
  res.append(dict(P=p,sigma_min=amp,tau_days=tau,logL=ll))
 print('linear',known['linear']['primary'],'all GP scores',np.round([x['logL']['primary']for x in res],2).tolist(),flush=True)
 return dict(signed_model_scores=known,activity=res)
class Split(System):
 def __init__(self,mode,lone):
  super().__init__(mode);self.lone=lone
 def theta(self,x):
  return [v for v in super().theta(x)if v[-1]!=self.lone]
 def events(self,x,steps=None,stop=1108.):
  q=super().events(x,steps,stop)
  # e or f on B has no other modeled companion and follows a linear ephemeris.
  o=self.clocks[self.lone];ind=4 if self.lone==3 else 6
  I,D=x[ind:ind+2];p=o.p*(1.+D/(500.*1440.))
  t=o.t0+(I+D*(o.t0-550.)/500.)/1440.
  q[self.lone]=t+p*np.arange(-2,int((stop-t)/p)+3)
  return q
def split():
 variants=[]
 for lone in (3,4):
  pred={};fits={}
  for m in MODES:
   s=Split(m,lone);fit=s.fit(n=120);ep=tref(s);v=projection_model(s,np.array(fit['x']),ep)
   idx=[i for i,r in enumerate(ep)if r[0]in [3,4]]
   assert [(ep[i][0]-3,ep[i][1])for i in idx]==list(zip(A.W,A.N))
   shift=np.array(v['shift'])[idx]+(np.array([ep[i][2]for i in idx])-A.A)*1440.
   cov=np.array(v['cov'])[np.ix_(idx,idx)]
   pred[m]=shift,cov
   fits[m]=dict(converged=fit['converged'],chi=fit['chi'],n=fit['n'],x=fit['x'])
  r=score(pred);print('single B-host',lone,r,flush=True)
  variants.append(dict(on_B='e'if lone==3 else'f',discovery=fits,logL=r))
 return variants
if __name__=='__main__':
 res=rotation()
 if '--activity-only'not in sys.argv:
  res['split']=split()
  res.update(status='post-hoc sensitivity only, no change to failed prospective result',previous=digest('test296/result.json'))
  save('post296.json',res)
