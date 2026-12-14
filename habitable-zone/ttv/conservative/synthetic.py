"""Pre-data synthetic tests. No import of any archive reader, lock or prediction."""
from pathlib import Path
import sys,ast,json,hashlib,math
import numpy as np
from scipy.stats import norm,beta
from scipy.special import ndtr,logsumexp
from collections import defaultdict
from dataclasses import dataclass,replace
import family
D=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
raw=(D/'replication.py').read_bytes()
defs={'Event','confidence','permutations','assess'}
tree=ast.parse(raw)
sel=[v for v in tree.body if isinstance(v,(ast.ClassDef,ast.FunctionDef))and v.name in defs or isinstance(v,ast.Assign)]
assert {v.name for v in sel if hasattr(v,'name')}==defs
exec(compile(ast.Module(sel,type_ignores=[]),'replication.py','exec'),globals())
def artificial():
 r=np.random.default_rng(884820911)
 # Two duplicate dimming trials and an inverted trial sharing their support,
 # a one-event false lead, and three known controls.
 plan=[];events=[]
 for i in range(7):
  control=i>=4
  k=1 if i<3 else i+8
  sg=1 if i!=2 else -1
  plan.append(dict(KIC=k,kind='retrospective'if control else'science',identified=control,key=str(i),
                   clock=dict(P=71.,E=165.,sign=sg)))
  for q in range(1,2 if i==3 else (3 if i<3 else 4)):
   u=r.normal(size=1600);j=330
   if 0<i<3:u=events[q-1].ring.copy()
   u[j]=4.
   delta=np.full(2048,4.);ll=np.stack([u[j]*delta-.5*delta**2,-u[j]*delta-.5*delta**2])
   events.append(Event(i=i,q=q,n=q,epoch=165.+71.*q,idx=j,start=240,end=480,key=(k,q),chan=q,ring=u,weight=1.,
          sap_z=4.,fixed=4.,simple=4.,inv_err=1.,depth=4.,anchor=4. if control else None,likelihood=ll,z_expected=delta))
 arm=dict(primary=7,primary_tails=14,stress=19*64+3,stress_tails=2*(19*64+3),
          critical=family.critical(7),critical_stress=family.critical(19*64+3))
 return dict(clocks=plan,family=arm),events
def perform():
 p,e=artificial()
 n=131071
 f,a=assess(e,p,n)
 neg=[replace(u,ring=-u.ring,sap_z=-u.sap_z,fixed=-u.fixed,simple=-u.simple,
              depth=-u.depth,likelihood=u.likelihood[::-1])for u in e]
 g,b=assess(neg,p,n)
 assert set(a)==set(b)and len(a)==6
 for cat in ['quarter','local']:
  assert np.array_equal(a[cat+'_both'],b[cat+'_both'])
  assert np.array_equal(a[cat+'_dimming'],b[cat+'_brightening'])
  assert np.array_equal(a[cat+'_brightening'],b[cat+'_dimming'])
 for before,after in zip(f['results'],g['results']):
  assert before['same']['z']==after['opposite']['z']
  assert before['same']['passed']==after['opposite']['passed']
  assert before['same']['phase']==after['opposite']['phase']
 r=f['results']
 assert r[0]['same']==r[1]['same']==r[2]['opposite']
 assert r[0]['same']['passed']and not r[0]['same']['strict']['passed']
 assert not r[3]['active']and not r[3]['same']['passed']
 assert f['controls_passed']==3
 assert f['mirror_excess'] and not f['calibrated'] and not f['retained']
 # A reversal of a D brightening that lands at the dimming clock must
 # block automatic review. Dropping that mock trial would change decisions.
 bounds=[confidence(np.array([0.,1.,2.,3.]),z)for z in [0.,2.,5.]]
 assert bounds[0]['upper']==1. and bounds[-1]['lower']==0.
 assert all(q['lower']<=q['count']/q['draws']<=q['upper']for q in bounds)
 return dict(source=sha(raw),scope='Algorithm toy only. No astronomical data.',shifts=n,active=[r0['active']for r0 in r],duplicate_bonferroni=p['family']['primary_tails'],controls=f['controls_passed'],phase={k:sha(v.tobytes())for k,v in a.items()},flipped_exact=True,blocked=bool(f['mirror_excess']),example=r[0]['same'])
if __name__=='__main__':
 x=perform()
 if sys.argv[1:]==['save']:
  with (D/'synthetic.json').open('x')as f:print(json.dumps(x,indent=1,allow_nan=False),file=f)
 elif (D/'synthetic.json').is_file():assert x==json.loads((D/'synthetic.json').read_text())
 print(x['source'],x['active'],x['controls'],x['flipped_exact'],x['blocked'])

