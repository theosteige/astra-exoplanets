"""Synthetic power of the already frozen scorer. Never reads a verification row."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path('pre296').resolve()))
from scoring import *
assert digest(HERE/'lock.json')=='6b36fe5976f861fa5445601cd06b069ae9bfb846b30b704c498456b3b68293e7'
def gains(sc,selected=None):
 best=(sc['a49']>sc['a44'])if selected is None else selected
 win=np.where(best,sc['a49'],sc['a44'])
 rival=np.where(best,sc['a44'],sc['a49'])
 return best,win-np.maximum(sc['known'],sc['linear']),win-np.maximum(rival,sc['a55']),win-np.maximum(sc['mirror44'],sc['mirror49'])
def calibrate(mod):
 rng=np.random.default_rng(11497958);out=[]
 for label in NULL:
  g=[]
  for mu,L,U,c in mod[label]:
   for j in range(8):
    z=mu+rng.standard_normal((1024,len(mu)))@L.T
    g.extend(gains(llh(mod,z))[1])
  assert len(g)==32768
  out.append(np.sort(g))
 return out
def assess_batch(X,sel,err,mod,null):
 sc=llh(mod,X[:,sel]);best,gain,margin,mir=gains(sc)
 p=np.max([(32769-np.searchsorted(a,gain,side='left'))/32769. for a in null],axis=0)
 nominal=(gain>np.log(100))&(margin>np.log(10))&(mir>np.log(10))&(p<.01)
 omission=np.ones(len(X),bool)
 for i in np.flatnonzero(sel):
  w=sel.copy();w[i]=False
  B,m=modelset(w,err);_,g,o,t=gains(llh(m,X[:,w]@B.T),best)
  omission&=(g>0)&(o>0)&(t>0)
 sensitivity=np.ones(len(X),bool)
 parts=[]
 for w,kwargs in [(sel,dict(scale=1.5)),(sel,dict(remove=True)),(sel&(W==0),{}),(sel&(W==1),{}),(sel,dict(only='delete11'))]:
  B,m=modelset(w,err,**kwargs);_,g,o,t=gains(llh(m,X[:,w]@B.T),best)
  sensitivity&=g>0
  parts.append(int(np.sum(nominal&(g>0))))
 robust=nominal&omission&sensitivity
 return dict(n=len(X),nominal=int(nominal.sum()),robust=int(robust.sum()),robust44=int(np.sum(robust&~best)),robust49=int(np.sum(robust&best)),nominal_pass_each=parts)
def run(n=2048):
 rows=[]
 for j,bad in enumerate([[],[1,4,7,11]]):
  mask=np.ones(len(S),bool);mask[bad]=False
  err=FLOOR.copy()*(1. if j==0 else 1.5)
  rng=np.random.default_rng(49001422+j);B,mods=modelset(mask,err)
  dist=calibrate(mods)
  for label in NULL+MAIN+['a55']+MIR:
   z=[]
   for mu,L,U,c in mods[label]:z.append(mu+rng.standard_normal((n//4,len(mu)))@L.T)
   X=np.zeros((n,len(S)));X[:,mask]=np.vstack(z)
   r=assess_batch(X,mask,err,mods,dist)
   print(j,label,r['nominal'],r['robust'],r['robust44'],r['robust49'])
   rows.append(dict(scenario=j,missing_slots=bad,error_multiplier=1 if j==0 else 1.5,model=label,**r))
 Path('power296.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':run()
