"""Predictive power, from signed NGTS observations and the public calendar only."""
from ground_clock import *
from datetime import datetime as DT
from scipy import sparse
from scipy.stats import norm
CAL=[(28,'2020-07-31','2020-08-25',600),(68,'2023-07-29','2023-08-25',200),(95,'2025-07-25','2025-08-20',200),(105,'2026-06-13','2026-07-11',200),(106,'2026-07-11','2026-08-09',200)]
N=256
def draws(z,n=N):
 # The samples on disk are ordered by period. Use different deterministic
 # stratified indices at calibration and trial time.
 return np.array(z['draws'])[np.floor((np.arange(n)+.5)*len(z['draws'])/n).astype(int)]
def visits():
 rg=np.random.default_rng(672910)
 data=[]
 for sec,a,b,seconds in CAL:
  dt=seconds/86400.;lo,hi=[(DT.fromisoformat(t)-DT(2014,12,8,12)).total_seconds()/86400. for t in (a,b)]
  assert 2000<lo<4350
  t=np.arange(lo+.5,hi-.5,dt);timefrac=(t-lo)/(hi-lo)
  # Generic loss scenario, no individual visits opened. One free gap per
  # 13 days historically or 6.5 d for newer data, plus quality loss.
  k=2 if sec<=28 else 4;ok=np.abs(timefrac*k-np.round(timefrac*k))>.07
  ok&=rg.random(len(t))>.105
  data.append((sec,t[ok],dt))
 return data
def matrices(t,dt,draws,sigma_1h=10000,include_signal=False):
 # Sparse unit-depth per-visit signals, optionally projected off a local
 # linear baseline at every predicted event. Validity uses only cadence times.
 noise=sigma_1h/np.sqrt(dt*24.)
 rows=[];cols=[];nums=[];nev=[]
 for idx,(p,e,h) in enumerate(draws):
  q=0
  dur=h/24.;window=2.35*dur
  for k in range(int(np.ceil((t[0]-e-window)/p)),int(np.floor((t[-1]-e+window)/p))+1):
   pred=e+k*p
   a,b=np.searchsorted(t,[pred-window,pred+window]);x=(t[a:b]-pred)
   if len(x)<6:continue
   H=transit_fn(x,h,dt)
   if not include_signal:
    if (x<-.55*dur).sum()<2 or (x>.55*dur).sum()<2 or np.sum(H) < max(.85,.5*dur/dt):continue
    U=x-x.mean();z=H-H.mean()-U*((H@U)/(U@U))
    coeff=z/noise
    q+=1
   else:coeff=H/noise
   rows.extend([idx]*len(x));cols.extend(range(a,b));nums.extend(coeff)
  nev.append(q)
 return sparse.csr_matrix((nums,(rows,cols)),shape=(len(draws),len(t))),np.asarray(nev)
def conditional(det,true,noise=10000.):
 rg=np.random.default_rng(4802);resp=[];power=[];random=[];ey=[];ny=[]
 ntrue=len(true);ntest=4096
 for sec,t,dt in visits():
  A,n=matrices(t,dt,det,noise);U,_=matrices(t,dt,true,noise,True)
  G=(A@A.T).toarray();X=(A@U.T).toarray();B=np.linalg.cholesky(G+np.eye(len(G))*np.max(np.diag(G))*1.e-10)
  random.append(rg.normal(size=(ntest,len(G)))@B.T)
  resp.append(X.T)
  power.append(np.diag(G));ny.append(n)
  now=np.median(t);k=np.round((now-true[0,1])/true[:,0]).astype(int)
  at=true[:,1]+k*true[:,0];off=lag(float(np.median(true[:,0])),at-np.median(at))*24.
  ey.append(dict(sec=sec,n=len(t),nominal_center=now,posterior_16_50_84_h=np.quantile(off,[.16,.5,.84]).tolist(),expected_events=np.quantile(n,[.1,.5,.9]).tolist()))
 resp=np.array(resp);pwr=np.array(power);r=np.array(random);V=pwr.sum(axis=0)
 valid=(np.count_nonzero(pwr,axis=0)>=3)&(np.sum(ny,axis=0)>=8)
 L=np.sqrt(V);assert np.all(L>0)
 rows=[];ix=rg.integers(0,ntrue,size=ntest)
 def test(depth):
  signal=depth*resp[:,ix,:]+r
  Z=signal.sum(axis=0)/L;Z[:,~valid]=-1.e20
  j=np.argmax(Z,axis=1);k=np.arange(ntest)
  per_sec=signal[:,k,j];z=Z[k,j]
  loo=np.min((per_sec.sum(axis=0)-per_sec)/np.sqrt(V[j]-pwr[:,j]),axis=0)
  consistent=(per_sec>0).sum(axis=0)>=3
  passed=(z>=5.8)&(loo>=4.)&consistent
  return dict(depth=depth,median_max=float(np.median(z)),individual_z=np.quantile(z,[.1,.5,.9]).tolist(),pass_approx=float(np.mean(passed)),z_floor=float(np.mean(z>=5.8)),loo4=float(np.mean(loo>=4.)))
 for depth in (0,10000.,13500.,18500.,22000.,26500.,29000.):rows.append(test(depth))
 return dict(note='power approximation only. Gaussian draws with first-order event window and sector checks, before empirical and other gates',effective_noise_ppm_hour=noise,n=ntest,ntrials=len(det),normal_max_bound=float(len(det)*norm.sf(5.8)),visits=ey,scenarios=rows)
def simulate():
 base=load(FORECAST/'posterior.json');det=draws(base[0])
 data=[conditional(det,np.array(base[i]['draws']))for i in (0,1)]
 for j,v in enumerate(data):
  print('Conditional',j,np.round([(t['depth'],t['median_max'],t['pass_approx'])for t in v['scenarios']],3).tolist(),flush=True)
  print([(a['sec'],np.round(a['posterior_16_50_84_h'],2).tolist(),a['expected_events'])for a in v['visits']],flush=True)
 return data
if __name__=='__main__':
 p=FORECAST/'simulations.json';r=simulate()
 if p.exists():assert load(p)==r
 else:record(p,r)
