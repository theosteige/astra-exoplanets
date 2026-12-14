"""Conditional ephemeris after the successful blind Campaign 16 check.

The registration and adjudication are immutable. All three campaigns now
contribute training data for future predictions in a different instrument.
"""
import csv,datetime,gzip,io,json,math
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.special import ndtri,logsumexp
from scipy.stats import qmc
from astropy.io import fits
from discovery_211904757 import E,ROOT,sources,seq,event_windows,save
from verify_211904757 import RESULT,authorized,source,decide
from acquire import A,sha,write
from joint import shape,evaluate,diagnostics,CAD,phase,mad

SEAL='fb5204924d62f12499d58f4634986683e71d96c9afb20b1c154f6d23b0842b49'
VERDICT='66b1fcb535ca49f0496c6d8a85b33df37e753ea2301bddd98c08cbb3b03148da'
BASE=ROOT/'joint'
CYCLES={5:[0,1,2],16:[36,37,38],18:[42,43]}

@lru_cache()
def confirmed_test():
 authorized(SEAL)
 if sha(RESULT.read_bytes())!=VERDICT:raise RuntimeError('Adjudication file changed')
 r=json.loads(RESULT.read_bytes())
 assert r['seal_sha256']==SEAL and decide(r['scores'])==r['outcome']=='recovery'
 return r
@lru_cache()
def merged():
 r=confirmed_test();ds=sources(E)
 prior={(q['source'],int(q['campaign'])):q['sha256']for q in csv.DictReader((ROOT/'measurements.csv').open())}
 for key in ('FCOR','PDC','K2SFF'):
  t,f,meta=source(E,SEAL,key)
  assert meta['sha256']==r['sources'][key]['sha256']
  for c,tt,ff,m in ds[key]:assert m['sha256']==prior[key,c]
  ds[key].insert(1,(16,t,f,meta))
 p=A/f'test/{E}_pdc16.fits'
 assert sha(p.read_bytes())==r['sources']['PDC']['sha256']
 with fits.open(p,memmap=False)as h:
  a=h[1].data;t=a['TIME'].astype(float);f=a['SAP_FLUX'].astype(float)
  k=(a['SAP_QUALITY']&1130799==0)&np.isfinite(t)&np.isfinite(f)&(f>0)
  ds['SAP'].insert(1,(16,t[k],(f[k]/np.median(f[k])-1.)*1.e6,r['sources']['PDC']))
 return ds
def trial():
 return json.loads((ROOT/'discovery.json').read_bytes())['clock']
def initial():
 v=trial()
 return v['first'],v['period'],v['duration'],.13,v['depth']
def views(tag='FCOR',degree=1,bound=4.,preserve=False,omit=()):
 w=event_windows(seq(merged()[tag]),trial(),degree=degree,bound=bound,preserve=preserve)
 return [l for l in w if l.j not in omit]
FIELDS='epoch_bkjd,period_d,duration_d,ingress_fraction,depth_ppm'
def integrate(w,nlog=16,draws=4096,seed=211904743):
 # Uniform ±0.036 d endpoint perturbations at cycles 0 and 43, log-uniform
 # duration on 0.025–0.14 d, uniform fractional ingress (per side) 0.04–0.47.
 e,p,d,g,h=initial()
 lo=np.array([-.036/d,-.036/d,np.log(.025/d),.04]);hi=np.array([.036/d,.036/d,np.log(.14/d),.47])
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
 y=np.stack([e+b*d,p+(v-b)*d/43.,d*np.exp(ld),ramp,depth],axis=1)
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
 for key,x in zip(FIELDS.split(',')+['tc43','tc100','tc200'],[*samples.T,*[samples[:,0]+j*samples[:,1]for j in [43,100,200]]]):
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
def tabular():
 # These compact exports contain the complete time series after archive
 # quality filtering. They are never an input to the locked decision.
 for tag,rawdata in merged().items():
  rows=np.vstack([np.c_[np.full(len(t),c),t,y]for c,t,y,m in rawdata])
  p=BASE/(tag+'_timeseries.csv.gz');a=io.StringIO()
  np.savetxt(a,rows,delimiter=',',header='camp,bkjd,flux_ppm',comments='',fmt=['%.0f','%.14f','%.10f'])
  if p.exists():np.testing.assert_allclose(np.loadtxt(p,delimiter=',',skiprows=1),rows,rtol=1.e-10,atol=1.e-8)
  else:write(p,gzip.compress(a.getvalue().encode(),mtime=0))
def local_export(mid):
 # Direct OOT-only linear baseline on the same local samples as the fit.
 # No in-transit flux enters this baseline or the reported OOT scatter.
 rows=[]
 for tag in ('FCOR','K2SFF','PDC'):
  for l in views(tag):
   c=mid[0]+l.j*mid[1];x=l.x+(l.c-c)
   h=shape(x,mid[2],mid[3]);oot=abs(x)>.75*mid[2]+.5*CAD
   assert oot.sum()>=5
   X=np.column_stack((np.ones(len(x)),x))
   w=np.linalg.lstsq(X[oot],l.y[oot],rcond=None)[0]
   r=l.y-X@w
   scale=mad(r[oot])
   for i in range(len(x)):
    rows.append(dict(source=tag,campaign=l.camp,cycle=l.j,bkjd=c+x[i],obs_dt_d=x[i],oot=int(oot[i]),shape=h[i],rel_flux=1.+r[i]*1.e-6,delta_ppm=r[i],oot_mad_ppm=scale,white_ppm=l.sig,red_ppm=l.red))
 save(BASE/'event_photometry.csv',rows)
def drawtable(name='posterior'):
 return np.loadtxt(BASE/(name+'.csv'),skiprows=1,delimiter=',')
def fit():
 reports=[];events=[];comp=[];hashes=[]
 modes=[
 ('posterior','FCOR',1,4.,False,()),
 ('quadratic','FCOR',2,5.,False,()),
 ('robust','FCOR',1,4.,False,(0,1)),
 ('unclipped','FCOR',1,4.,True,()),
 ('sff','K2SFF',1,4.,False,()),
 ('pdc','PDC',1,4.,False,())]
 for name,tag,degree,bound,keep,omit in modes:
  w=views(tag,degree,bound,keep,omit)
  if name=='posterior':assert [l.j for l in w]==[j for q in CYCLES.values()for j in q]
  x,ess=integrate(w,nlog=16 if name=='posterior'else 15)
  if ess<900:raise RuntimeError('Check effective sample count '+name)
  digest=table(BASE/(name+'.csv'),x)
  hashes.append(dict(model=name,source=tag,degree=degree,bound=bound,keep_spikes=keep,omit=' '.join(map(str,omit)),sha256=digest))
  reports.extend(summarize(x,ess,name))
  mid=np.median(x,axis=0);ev=depths(w,mid)
  events.extend(dict(model=name,**e) for e in ev)
  comp.extend(dict(model=name,sample=k,**v)for k,v in contrasts(ev).items())
  print(name,'hash',digest,'ess',round(ess),'params',np.round(mid,8),'spread',np.round(np.std(x,axis=0),8),'score',weighted(ev),flush=True)
  if name=='posterior':
   local_export(mid)
   save(BASE/'events.csv',ev)
 save(BASE/'posteriors.csv',hashes)
 save(BASE/'summary.csv',reports)
 save(BASE/'event_variants.csv',events)
 save(BASE/'depths.csv',comp)
 if '--timeseries' in __import__('sys').argv:tabular()
if __name__=='__main__':fit()
