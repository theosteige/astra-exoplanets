"""Sensitivity model for planning only. Does not assign or open actual science quarters."""
from public_meta import priority,D
import numpy as np
import csv,gzip,json,hashlib,math
from collections import defaultdict
def metadata():
 # The previously signed discovery logs provide approximate observation calendars for all Q1-Q17.
 b=defaultdict(list)
 with gzip.open(D.parent/'frontier/receipts.jsonl.gz','rt')as f:
  for row in map(json.loads,f):
   for v in row['sources']:b[v['q']].append([v['TSTART'],v['TSTOP'],v['selected']*.02043360/(v['TSTOP']-v['TSTART'])])
 return {k:np.median(a,axis=0)for k,a in b.items()}
def trial(r,cal,draws=32768):
 seed=int(hashlib.sha256(('Metadata only 028 '+r['source_id']).encode()).hexdigest()[:8],16)
 rng=np.random.default_rng(seed)
 q=np.array([i for i,c in enumerate(r['mask'])if c=='1'and i])
 assert len(q)==int(r['nq'])
 nq=len(q);obs=np.array([cal[i]for i in q])
 p=np.exp(rng.uniform(np.log(float(r['venus'])),np.log(float(r['mars'])),size=draws))
 e=rng.random(draws)*p
 # Uniform random nominal masks, only for averaging over possible plans. Keep endpoints.
 score=rng.uniform(size=(draws,nq));score[:,[0,-1]]=2.
 test=score.argsort(axis=1).argsort(axis=1)<max(3,round(.35*nq))
 k0=np.ceil((obs[None,:,0]-e[:,None])/p[:,None])
 k1=np.floor((obs[None,:,1]-e[:,None])/p[:,None])
 available=np.maximum(0,k1-k0+1).astype(int)
 use=rng.binomial(available,np.clip(obs[None,:,2],.35,.98))
 a=((~test)*use).sum(axis=1);b=(test*use).sum(axis=1)
 nt=((~test)&(use>0)).sum(axis=1);nr=(test&(use>0)).sum(axis=1)
 cover=(a>=4)&(b>=3)&(nt>=3)&(nr>=2)
 R=float(r['R']);M=float(r['M']);noise=float(r['cdpp3'])
 # Conditional on non-grazing transit, uniform impact parameter to one stellar radius.
 impact=rng.random(draws);chord=np.sqrt(1.-impact**2)
 geom=.00465047*R/(M*(p/365.256)**2)**(1./3.)
 hours=1.8149*R*(p/M)**(1./3.)*chord
 # 0.87 approximates the transit shape and local trend losses. Add a finite integration penalty.
 per=.87e6*(.0091577/R)**2/noise*(hours/3.)**.30*np.sqrt(np.minimum(1.,hours/.98))
 train=per*np.sqrt(a);hold=per*np.sqrt(b)
 answer=dict(KIC=r['KIC'],source_id=r['source_id'],category=r['survey'],quarters=nq,
   eligible_quarters=q.tolist(),secure=r['secure4']=='True',geometry=float(geom.mean()),covered=float(cover.mean()),
   star_R=R,prelim_reach=float(r['Rlim']),standard_error_model=noise,draws=draws)
 for label,f in [('low',1.5),('base',1.),('high',.67)]:
  detect={}
  for name,lo,hi in [('earth',1.,1.5),('rocky_upper',1.5,1.6),('larger',1.6,2.),('upper',2.,2.5)]:
   # Integrate over a uniform radius distribution in each bin exactly, conditional on the phase draws.
   floor=np.sqrt(np.maximum(8.*f/np.maximum(train,1e-10),4.*f/np.maximum(hold,1e-10)))
   frac=np.clip((hi-floor)/(hi-lo),0.,1.)
   detect[name]=float(np.mean(geom*frac*cover))
  detect['lambda_rocky']=.24*detect['earth']+.21*.2*detect['rocky_upper']
  detect['lambda_le2']=detect['lambda_rocky']+.21*.8*detect['larger']
  detect['lambda_planning']=detect['lambda_le2']+.10*detect['upper']
  answer[label]=detect
 return answer
def summary(rows):
 totals={}
 for f in ['low','base','high']:
  z={k:sum(v[f][k]for v in rows)for k in rows[0][f]}
  z['chance_planning']=1.-math.exp(-z['lambda_planning'])
  totals[f]=z
 return dict(N=len(rows),quarters=sum(v['quarters']for v in rows),geometry=sum(v['geometry']for v in rows),rates=totals)
def run():
 cal=metadata();results=[trial(x,cal)for x in priority()]
 totals={}
 for label,test in [('all',lambda r:True),('BKG',lambda r:r['category']=='background'),('APEX',lambda r:r['category']=='apex'),('strict',lambda r:r['secure'])]:
  z=summary([r for r in results if test(r)]);totals[label]=z
  print(label,z['N'],z['quarters'],round(z['geometry'],4),*[tuple(round(z['rates'][f][k],6)for k in ['lambda_rocky','lambda_le2','lambda_planning'])for f in ('low','base','high')],flush=True)
 a=sorted(results,key=lambda r:r['base']['lambda_planning'],reverse=True)
 print('Order',[(r['KIC'],round(r['base']['lambda_rocky'],6),round(r['base']['lambda_planning'],6))for r in a[:10]])
 (D/'power.json').write_text(json.dumps(dict(model='Projected yield before alias rejection, prior reports and validation. Optimistic HZ rates 0.24 for 1-1.5, 0.21 for 1.5-2, illustrative 0.10 for 2-2.5. Uniform log-period and uniform within radius bins. Low and high correspond to 1.50 and 0.67 times median planning noise.',calendar={str(q):v.tolist()for q,v in cal.items()},totals=totals,stars=a),indent=1,allow_nan=False)+'\n')
if __name__=='__main__':run()
