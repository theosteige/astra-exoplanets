"""Access predeclared tests only after lock and split verification. Fixed epochs only."""
from common import *
import lock_batch as L
from types import SimpleNamespace
import search, triage, acquire, fallback, cuts, native
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import io,traceback
BASE=Path('heldout')
def readlock():
 d=L.verify();d['sha256']=L.sig(L.LOCK)
 trial=pd.read_csv(L.BASE/'clocks.csv');test=pd.read_csv(L.BASE/'tests.csv')
 stars,visits=L.schedule();targets=set(zip(test.tic,test.sector));assert targets<=set(visits)
 for c in trial.itertuples(index=False):
  q=test[test.clock==c.clock];assert len(q)
  assert np.all(q.tic==c.tic) and np.max(abs(c.t0_bjd+c.p*q.cycle-q.BJD_TDB))<1.e-6
  assert c.tic not in L.EXCLUDED
 d['targets']=targets
 return trial,test,d,stars,visits

def one(pair,d,stars,visits):
 tic,sec=map(int,pair)
 assert (tic,sec)in d['targets'] and now()>d['utc']
 row=visits[tic,sec]
 assert row['discovery']=='False' and row['role']=='test'
 prod=row['method'];steps=[]
 x=SimpleNamespace(tic=tic,sector=sec,file=row['file'],method=prod,discovery=False,role='test')
 # First available product only. No flux-dependent choice between reductions.
 if prod in ('2min','qlp'):
  result=acquire.get_one(x,BASE/prod);steps.append((prod,result))
  if result!='absent':return steps
 if prod=='qlp' and sec<=86:
  data=fallback.pick(tic,sec)
  if data['urls']:
   x.method='spoc_ffi';x.file=data['urls'][0]
   result=acquire.get_one(x,BASE/x.method);steps.append((x.method,result))
   if result!='absent':return steps
  else:steps.append(('spoc_ffi',str(data['code'])))
 # Latest sectors or QLP footprint without a released product.
 try:result=cuts.cut(tic,sec,row,stars[tic],BASE/'cutout',d)
 except Exception as e:result='missing '+type(e).__name__+' '+str(e)[:85]
 steps.append(('cutout',result));return steps

def get():
 trial,test,d,stars,visits=readlock();BASE.mkdir(exist_ok=True)
 assert now()>d['utc']
 keys=sorted(d['targets'],key=lambda k:(visits[k]['method']=='cutout',k))
 print('reading verified test list',len(keys),d['sha256'],now(),flush=True)
 with ThreadPoolExecutor(2)as pool:
  for k,v in zip(keys,pool.map(lambda k:one(k,d,stars,visits),keys)):
   print(*k,json.dumps(v),now(),flush=True)

def series(c,obs,d):
 stars,sets,eps=search.info()
 both=[{},{},{}];used=[]
 for sec,g in obs.groupby('sector'):
  assert (c.tic,sec) in d['targets'] and sec not in sets[c.tic]
  paths=[BASE/k/str(c.tic)/f'{sec:03d}.npz'for k in ('2min','qlp','spoc_ffi','cutout')]
  paths=[p for p in paths if p.exists()]
  if not paths:continue
  assert len(paths)==1
  f=paths[0];m=json.loads(f.with_suffix('.json').read_bytes());b=f.read_bytes()
  assert m['utc']>d['utc'] and sha(b)==m['extracted_sha']
  assert m['sector']==sec and m['tic']==c.tic
  with np.load(io.BytesIO(b)) as a:
   t=a['t']
   for output,k in zip(both,['f','raw']):
    val=search.clean(t,a[k],stars[c.tic],eps.get(c.tic,[]),c.p if c.type=='control' else 0.)
    if val is None:continue
    output[sec]=val
    if k=='raw':both[2][sec]=native.scale_sap(val,m.get('crowd'))
  used.append(f"{sec}/{m['method']}")
 return both,' '.join(used)

def row(c):
 return SimpleNamespace(hours=c.hours,depth=abs(c.depth_ppm),sign=np.sign(c.depth_ppm),p=c.p,epoch=c.t0_bjd-2457000.)
def evaluate(t,s):
 return triage.assess(t,s) if t else {}
def phasecheck(a,r,trial):
 delta=[]
 for j in range(1,256):
  other=SimpleNamespace(**vars(r));other.epoch+=j*r.p/256.
  x=evaluate(a,other)
  delta.append([j,x.get('nvis',0),x.get('dln_fixed',0.),x.get('dln_minus',0.)])
 q=np.asarray(delta)
 m=q[:,1]>=trial['nvis']
 return dict(n_alternate=len(q),n_observed=int((q[:,1]>0).sum()),n_comparable=int(m.sum()),n_exceed=int(np.sum(q[:,2]>=trial['dln_fixed'])),n_reverse_exceed=int(np.sum(q[:,3]>=trial['dln_fixed'])),n_comparable_exceed=int(np.sum(m&(q[:,2]>=trial['dln_fixed']))),all_shifts=delta)
def run():
 trial,test,d,stars,visits=readlock();out=[]
 assert BASE.exists()
 for c in trial.itertuples(index=False):
  sel=test[test.clock==c.clock]
  (a,b,sc),used=series(c,sel,d)
  r=row(c);z=evaluate(a,r);raw=evaluate(sc,r);unscaled=evaluate(b,r)
  for v in [z,raw]:
   if not v:continue
   for ev in json.loads(v['details']):
    assert ((sel.sector==ev['sec'])&(sel.cycle==ev['n'])).any(),(ev,c.clock)
  y={**c._asdict(),'used':used,'expected':len(sel),'test_n':z.get('nvis',0),'raw_n':raw.get('nvis',0)}
  for tag,sol in [('t_',z),('r_',raw),('u_',unscaled)]:
   for k in ['zc','dropgp','dln_fixed','dln_minus','depthgp','sgp','cover','side','zmin','zmax','details']:
    y[tag+k]=sol.get(k,np.nan)
  y['screen_hit']=bool(z and raw and z['dln_fixed']>=4. and z['dln_minus']<0 and z['zc']>=4 and raw['dln_fixed']>0 and raw['zc']>=2.50 and z['cover']>=.70 and z['side']>=.15)
  if z and z['dln_fixed']>=2.0:
   p=phasecheck(a,r,z)
   (BASE/(c.clock+'-phases.json')).write_text(json.dumps(p,indent=1))
   y.update({k:v for k,v in p.items()if k!='all_shifts'})
  out.append(y)
  print(c.clock,used,'n',y['test_n'],'dl',round(y['t_dln_fixed'],2),'raw',round(y['r_dln_fixed'],2),'screen',y['screen_hit'],flush=True)
 df=pd.DataFrame(out)
 df.to_csv(BASE/'tests_scored.csv',index=False)
 print(df.groupby('type').agg(trials=('tic','size'),visited=('test_n',lambda v:(v>0).sum()),hit=('screen_hit','sum')))
if __name__=='__main__':
 if sys.argv[1]=='get':get()
 elif sys.argv[1]=='evaluate':run()
 elif sys.argv[1]=='verify':print(readlock()[2]['sha256'])
