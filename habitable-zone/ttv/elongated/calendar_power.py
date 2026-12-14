"""Calendar-only Monte Carlo. Optimize a quarterly 2+2 split without looking at individual dates."""
import numpy as np,pandas as pd
from scipy.special import ndtr
from pathlib import Path
import hashlib,itertools,functools
D=Path(__file__).resolve().parent
CAL=pd.read_csv(D/'calendar.csv')
BEGIN=CAL.start.to_numpy();END=CAL.end.to_numpy();S=END-BEGIN
def mask(row):
 q=np.flatnonzero(np.array(list(row.st_quarters.zfill(17)))=='1')
 assert len(q)==row.nq
 return q
@functools.lru_cache(None)
def splits(q):
 q=np.asarray(q);n=len(q);rows=[]
 # Full enumeration for 2–11 quarters, with at least 30% of observing time on either side.
 for n0 in range(max(1,int(.32*n)),min(n,1+int(np.ceil(.69*n)))):
  c=np.array(list(itertools.combinations(range(n),n0)));a=np.zeros((len(c),n),dtype=np.uint8);a[np.arange(len(c))[:,None],c]=1
  if n>3:a=a[(a.sum(axis=1)>1)&(a.sum(axis=1)<n-1)]
  if len(a)==0:continue
  days=a@S[q]
  a=a[(days>S[q].sum()*.3)&(days<S[q].sum()*.70)]
  rows.extend(a)
 if not rows:return np.array([np.arange(n)<(n//2)],dtype=np.uint8)
 a=np.array(rows,dtype=np.uint8);seasons=np.unique(q%4)
 k=np.column_stack([a[:,q%4==s].sum(axis=1) for s in seasons]);h=np.array([sum(q%4==s)for s in seasons])
 # Both sides should span two seasons whenever such a split exists.
 good=(np.sum(k>0,axis=1)>1)&(np.sum(h-k>0,axis=1)>1)
 if np.any(good):a=a[good]
 return a
def trials(v,q,size,seed):
 rng=np.random.default_rng(seed)
 p=v.prv*np.exp(rng.random(size)*np.log(v.pem/v.prv))
 phi=rng.random(size);impact=rng.uniform(.03,.93,size)
 counts=np.zeros((size,len(q)),np.uint8)
 for j,i in enumerate(q):
  counts[:,j]=(np.floor((END[i]-.6)/p+phi)-np.floor((BEGIN[i]+.6)/p+phi)).astype(np.uint8)
 keep=min(.945,.94*v.available/np.sum(S[q]))
 counts=rng.binomial(counts.astype(int),keep).astype(np.uint8)
 # Duration and limb-darkening penalty. A further 15% sensitivity loss is deliberately assumed.
 strength=.85*v.z1*(p/v.P)**.09*(1.-impact*impact)**.25
 geom=.00465047*v.Rad/(v.Mass*(p/365.256)**2)**(1./3.)
 good=np.zeros(size,int)
 for j in set(q%4):good+=np.any(counts[:,q%4==j]>0,axis=1)
 live=(counts.sum(axis=1)>=4)&(good>=2)
 return counts,geom,strength,live
def evaluate(v,q,bits,size,seed):
 count,geom,z,live=trials(v,q,size,seed)
 tally={};lab='rocks','small'
 nlive=int(live.sum())
 if nlive:
  x,inv=np.unique(count[live],axis=0,return_inverse=True)
  A=x@bits.T
  total=x.sum(axis=1)[:,None].astype(int);B=total-A
  legal=(A>=2)&(B>=2)
  tally['paired']=np.bincount(inv)@legal/size
  tally['triple']=np.bincount(inv)@(legal&(A>=3))/size
  # Per realization and discrete number of discovery events, estimate prospective detection power.
  # A 7.4 discovery score and 4.6 verification score alone do not imply validation.
  count_total=count[live].sum(axis=1).astype(int)
  for rad,label in ((1.6,'rock'),(2.4,'small')):
   per=z[live]*rad**2
   w=np.zeros((len(x),int(total.max())+1))
   for n in range(2,int(total.max())-1):
    hold=np.maximum(0,count_total-n)
    strong=ndtr(per*np.sqrt(n)-7.4)*ndtr(per*np.sqrt(hold)-4.6)
    pair=np.where(n==2,ndtr(per-3.5)**2,1.)
    w[:,n]=np.bincount(inv,geom[live]*strong*pair,minlength=len(x))
   f=np.take_along_axis(w,A,axis=1)*legal
   tally[label]=f.sum(axis=0)/size
   tally[label+'3']=np.where(A>=3,f,0.).sum(axis=0)/size
 else:
  for l in ('paired','triple','rock','small','rock3','small3'):tally[l]=np.zeros(len(bits))
 return tally
def rank(v):
 q=mask(v);bits=splits(tuple(q));k=int(v.KIC)
 train=evaluate(v,q,bits,768,k+543821)
 score=1.5*train['rock']+train['small']+.13*train['small3']
 selected=bits[np.argmax(score)]
 half=np.arange(len(q))<len(q)//2
 nominal=np.arange(len(q))<round(.68*len(q))
 ids=evaluate(v,q,np.stack([selected,half,nominal]).astype(np.uint8),6144,k+314142)
 tr=' '.join(map(str,q[selected==1]+1));te=' '.join(map(str,q[selected==0]+1))
 h=dict(KIC=k,tr=tr,te=te,ntr=int(selected.sum()),nte=int(len(selected)-selected.sum()))
 for i,s in enumerate(['','half_','nominal_']):
  for j,r in ids.items():h[s+j]=r[i]
 return h
def run():
 allrows=pd.read_csv(D/'targetable.csv.gz',dtype={'st_quarters':str})
 m=allrows[(allrows.status=='clear')&allrows.short&(allrows.nq>=2)&(allrows.events>=2.25)&allrows.plausible&(~allrows.koi|allrows.known.gt(0))]
 print('static input',len(m),flush=True)
 f=pd.DataFrame([rank(v)for v in m.itertuples()]);x=m.merge(f,on='KIC',validate='1:1');assert len(x)==len(m)
 # Numerical scenario only, not an occurrence estimate. No novelty, vetting or validation factor here.
 x['weight']=(1.+(x.known>=1)*3.+(x.known>=2)*5.)*(.15*x.rock+.07*x.small)
 x=x.sort_values('weight',ascending=False);x.to_csv(D/'design.csv',index=False)
 for label,y in [('all',x),('S/N16≥3.5',x[x.z16x>=3.5]),('first5',x[x.early]),('known',x[x.known>0]),('top100',x.head(100)),('top200',x.head(200))]:
  print(label,len(y),'joint≥10%',sum(y.paired>.10),'visits',y.ntr.sum(),y.nte.sum(),'mean joint',round(y.paired.mean(),4),'total geometric times detection',*[round(y[k].sum(),5)for k in ['rock','small','rock3','small3','half_rock','half_small','nominal_rock','nominal_small','weight']])
 print(x[['KIC','nq','known','kepmag','Teff','prv','dr25','z16x','paired','triple','rock','small','tr','te']].head(16).round(5).to_string(index=False))
if __name__=='__main__':run()
