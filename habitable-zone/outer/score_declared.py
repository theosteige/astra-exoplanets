"""Constrain the frozen scorer to the explicitly listed cycles in tests.csv.
The original all-visit assertion caught an undeclared S106 crossing due to
a longer TESSCut span than the planning table. All extra crossings are excluded.
Fixed controls and alternate phases still operate on the full declared sectors.
"""
from test_batch import *
import acquire_tests

def declared(seq,r,sel):
 out={}
 for sec,(t,y,cad,wn) in seq.items():
  cycles=sel.loc[sel.sector==sec,'cycle'].to_numpy(int)
  keep=np.isin(np.rint((t-r.epoch)/r.p).astype(int),cycles)
  if keep.any():out[sec]=(t[keep],y[keep],cad,wn)
 return out

def run():
 trial,test,d,stars,visits=readlock();out=[]
 assert BASE.exists()
 for c in trial.itertuples(index=False):
  sel=test[test.clock==c.clock]
  (a,b,sc),used=series(c,sel,d)
  r=row(c)
  z=evaluate(declared(a,r,sel),r)
  raw=evaluate(declared(sc,r,sel),r)
  unscaled=evaluate(declared(b,r,sel),r)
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
 skip=acquire_tests.verify()
 for tic,sec in skip:
  assert not list(BASE.glob(f'*/{tic}/{sec:03d}.npz'))
 run()
