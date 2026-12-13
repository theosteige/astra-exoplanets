"""Exploratory K2 C6+C17 trapezoid ephemeris of EPIC 212609826.

These draws are for prospective testing in other archives. Both campaigns
are training data here. The C17 joint miss remains unchanged.
"""
from combined_k2 import *
from scipy.special import ndtri
FIELDS='epoch_bkjd,period_d,duration_d,ingress_fraction,depth_ppm'
def integrate(w,nlog=16,draws=4096,seed=212609826):
 # Uniform ±0.036 d endpoint perturbations at cycles 0 and 57, log-uniform
 # duration on 0.017–0.11 d, uniform fractional ingress (per side) 0.04–0.47.
 e,p,d,g,h=initial()
 lo=np.array([-.036/d,-.036/d,np.log(.017/d),.04]);hi=np.array([.036/d,.036/d,np.log(.11/d),.47])
 def calc(a):
  q=[evaluate(w,d,1,a[j:j+4096])for j in range(0,len(a),4096)]
  return [np.concatenate(k)for k in zip(*q)]
 def unif(n,seed):
  q=qmc.Sobol(4,scramble=True,seed=seed).random_base2(n)
  return lo+(hi-lo)*q
 def prob(logwt):
  return np.exp(logwt-logsumexp(logwt))
 logu=-np.log(hi-lo).sum()
 u=unif(nlog-1,seed)
 ll,_,_=calc(u)
 # A broad tempered Gaussian component plus 20% uniform exploration.
 r=prob(ll/1.5);mu=r@u
 cov=(u-mu).T@(r[:,None]*(u-mu))+np.diag(np.square([.006,.006,.015,.01]))
 cov*=1.9
 a=ndtri(qmc.Sobol(4,scramble=True,seed=seed+1).random_base2(nlog))@np.linalg.cholesky(cov).T+mu
 x=np.vstack((unif(nlog-2,seed+2),a))
 x=x[((x>=lo)&(x<=hi)).all(1)]
 lq=-.5*np.sum(((x-mu)@np.linalg.inv(cov))*(x-mu),axis=1)-.5*np.linalg.slogdet(cov)[1]-2.*np.log(2.*np.pi)
 lq=np.logaddexp(np.log(.2)+logu,np.log(.8)+lq)
 ll,dep,sd=calc(x);wt=prob(ll-lq)
 rng=np.random.default_rng(seed+3)
 ix=np.searchsorted(wt.cumsum(),(np.arange(draws)+rng.uniform(size=draws))/draws)
 b,v,ld,ramp=x[ix].T
 depth=dep[ix]+sd[ix]*rng.normal(size=draws)
 bad=depth<=0
 while bad.any():
  depth[bad]=dep[ix[bad]]+sd[ix[bad]]*rng.normal(size=bad.sum())
  bad=depth<=0
 y=np.stack([e+b*d,p+(v-b)*d/57.,d*np.exp(ld),ramp,depth],axis=1)
 return y,float(1./np.sum(wt**2))
def table(destination,samples):
 content=io.StringIO()
 np.savetxt(content,samples,delimiter=',',header=FIELDS,comments='',fmt='%.16g')
 data=content.getvalue().encode()
 if destination.exists():
  old=np.loadtxt(destination,delimiter=',',skiprows=1)
  if not np.allclose(old,samples,rtol=2e-10,atol=1.e-9):raise RuntimeError('regeneration mismatch')
 else:write(destination,data)
 return sha(destination.read_bytes())
def summarize(samples,ess,name):
 entries=[]
 for key,x in zip(FIELDS.split(',')+['tc57','tc130','tc200'],[*samples.T,*[samples[:,0]+j*samples[:,1]for j in [57,130,200]]]):
  q=np.quantile(x,[.005,.025,.16,.5,.84,.975,.995])
  entries.append(dict(model=name,ess=ess,parameter=key,mean=np.mean(x),sd=np.std(x),
   **{k:t for k,t in zip('p005 p025 p16 p50 p84 p975 p995'.split(),q)}))
 return entries
def depths(w,pars,sign=1):
 # Fixed common finite-exposure template at a given clock.
 events=[]
 for L in w:
  v=diagnostics(L,*pars[:4],sign)
  if v:events.append(v)
 return events
def weighted(events):
 if not events:return dict(n=0,z=None,depth=None,err=None,chi=None,drop=None)
 d=np.array([v['depth'] for v in events]);we=np.array([v['err']**-2 for v in events])
 se=1./np.sqrt(we.sum());m=we@d/we.sum();j=np.argmax(np.sqrt(we)*d)
 drop=(d@we-d[j]*we[j])/np.sqrt(we.sum()-we[j])if len(d)>1 else None
 return dict(n=len(events),z=m/se,depth=m,err=se,chi=we@((d-m)**2)/max(1,len(d)-1),drop=drop)
def contrasts(events):
 out={name:weighted([v for v in events if v['cycle']%2==i])for i,name in enumerate(['even','odd'])}
 out.update({'C'+str(c):weighted([v for v in events if v['campaign']==c])for c in CYCLES})
 out['all']=weighted(events)
 return out
def fit():
 w,info=views(return_detail=True)
 assert len(w)==9
 x,ess=integrate(w)
 assert ess>3000
 digest=table(BASE/'posterior.csv',x)
 save(BASE/'posterior_summary.csv',summarize(x,ess,'PDC'))
 save(BASE/'training_windows.csv',info)
 mid=np.median(x,axis=0);ev=depths(w,mid)
 save(BASE/'training_events.csv',ev)
 save(BASE/'clock_contrasts.csv',[dict(sample=k,**v)for k,v in contrasts(ev).items()])
 print('Posterior',digest,round(ess),np.median(x,axis=0),np.std(x,axis=0),flush=True)
 print('Extrapolation',np.std(x[:,0]+x[:,1]*130)*24.*60,np.std(x[:,0]+x[:,1]*200)*24.*60,'min',flush=True)
 print('Light loss',weighted(ev),'events',[round(z['z'],2)for z in ev],flush=True)
def drawtable():return np.loadtxt(BASE/'posterior.csv',delimiter=',',skiprows=1)
if __name__=='__main__':fit()
