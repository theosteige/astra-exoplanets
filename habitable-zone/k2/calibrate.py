"""Deterministic sensitivity and sign checks on discovery light curves only."""
from acquire import *
from acquire_ext import ext_sample,LOCKS
import math,random
from collections import Counter
PLAN=D/'injections.csv';N=48
def selection():
 s=io.StringIO();w=csv.writer(s,lineterminator='\n')
 w.writerow('stage epic rp period epoch duration depth mirror'.split())
 for stage in ['primary','external','blocked']:
  stars=sample() if stage=='primary'else ext_sample(stage)
  cand=[q for q in stars.values()if q.known=='False'and not q.control and q.r<.55 and 3<q.prv and q.prg<36 and q.snr1>4]
  cand.sort(key=lambda r:sha(('sign-k2-v1/'+str(r.epic)).encode()))
  if len(cand)<N:raise RuntimeError('small cohort')
  for j,r in enumerate(cand[:N]):
   rng=random.Random(301+r.epic);p=r.prv*(r.prg/r.prv)**rng.uniform(.08,1.15)
   epoch=2300.+p*rng.random()
   rp=[1.,1.4,2.][j%3];depth=(rp/(r.r*109.076))**2*1.e6
   d=1.815*r.r*(p/r.mass)**(1/3)/24*math.sqrt(1.-rng.uniform(.1,.75)**2)
   w.writerow([stage,r.epic,rp,p,epoch,d,depth,int(j<4)])
 return s.getvalue().encode()
def create():
 if PLAN.exists():raise RuntimeError('plan exists')
 b=selection();write(PLAN,b)
 meta=dict(utc=stamp(),sha256=sha(b),splits=dict(primary=LOCK,**LOCKS),
  policy='Deterministic sample per stage. Inject fixed-depth trapezoids on discovery times before cadence filtering. No host or test data. Evaluate the exact period with a 0.5% tolerance and maximum timing mismatch of 0.75 injected durations across all observed centers. The first four per cohort must give the same scores after flux inversion and exchanging signs. Missing and insufficiently covered trials remain in the ledger. This matched-template calibration is optimistic and is not a population completeness estimate.')
 write(PLAN.with_suffix('.json'),(json.dumps(meta,indent=2)+'\n').encode());print(meta['sha256'])
def evaluate(stage):
 import numpy as np
 from clean_search import scan_clean,stellar,raw,masked
 from search import phase,CAD
 from search_ext import process,train
 meta=json.loads(PLAN.with_suffix('.json').read_text())
 if sha(PLAN.read_bytes())!=meta['sha256']:raise RuntimeError('injection table changed')
 primary=stage=='primary'
 stars=sample()if primary else ext_sample(stage)
 if primary:st=stellar()
 rows=[]
 for rec in csv.DictReader(PLAN.open()):
  if rec['stage']!=stage:continue
  r=stars[int(rec['epic'])];mirror=int(rec['mirror'])
  p,e,d,depth=inject=tuple(float(rec[k])for k in ['period','epoch','duration','depth'])
  def trial(sg):
   if primary:return scan_clean(r,st,inject=inject,mirror=sg)
   return process(stage,r,inject=inject,mirror=sg)
  def obs():
   if primary:
    for c,t,y,q in raw(r):yield t
   else:
    x=train(stage,r)
    if x is not None:yield x[0]
  mid=[]
  for t in obs():
   idx=np.unique(np.rint((t-e)/p)).astype(int)
   for tc in e+idx*p:
    if (abs(t-tc)<.5*d).sum()>=max(2,.48*d/CAD) and (t<tc-.7*d).sum()>=3 and (t>tc+.7*d).sum()>=3:mid.append(tc)
  x=trial(1.)
  positive=[];negative=[];sym='not_run'
  if x:
   if mirror:
    v=trial(-1.)
    keys='period epoch duration mes depth rank_score rank'.split()
    for sign in [1,-1]:
     a=np.array([[z[k]for k in keys]for z in x['hits'] if z['sign']==sign])
     b=np.array([[z[k]for k in keys]for z in v['hits'] if z['sign']==-sign])
     np.testing.assert_allclose(a,b,rtol=1.e-6,atol=1.e-8)
    sym='ok'
   for h in x['hits']:
    if abs(h['period']/p-1)>.005 or len(mid)<2:continue
    if max(abs(phase(np.array(mid),h['period'],h['epoch'])))>.75*d:continue
    (positive if h['sign']==1 else negative).append(h)
  best=max(positive,key=lambda h:h['rank_score'],default={})
  rows.append(dict(**rec,supported=len(mid),run=bool(x),hit=bool(positive),anti_hit=bool(negative),symmetry=sym,
                   found_period=best.get('period',''),mes=best.get('mes',''),rank=best.get('rank','')))
  if len(rows)%12==0:print(stamp(),stage,len(rows),flush=True)
 s=io.StringIO();w=csv.DictWriter(s,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 path=Path('findings')/f'injections_{stage}.csv';data=s.getvalue().encode()
 if path.exists():
  refs=list(csv.DictReader(path.open()));new=list(csv.DictReader(io.StringIO(data.decode())))
  assert len(refs)==len(new)
  for a,b in zip(refs,new):
   for k in a:
    if a[k]==b[k]:continue
    assert k in ['mes','found_period']and math.isclose(float(a[k]),float(b[k]),rel_tol=1.e-5)
 else:write(path,data)
 print(stage,Counter((r['rp'],r['supported']>=2,r['hit'])for r in rows),Counter(r['symmetry']for r in rows),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='create':create()
 else:evaluate(sys.argv[1])
