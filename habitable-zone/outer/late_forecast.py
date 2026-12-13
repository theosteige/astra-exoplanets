"""Conditional predictions for integer aliases that share the discovery coverage."""
import json,math
from pathlib import Path
import pandas as pd
from late_roster import read
def alternatives(clocks):
 byname={x.clock:x for x in clocks.itertuples(index=False)}
 raw={x['type']+'_'+x['tic']+'_'+x['order']:x for x in read('late/screen.csv')if x['usable']=='True'}
 forecasts=[];epochs=[]
 for a in read('late/alias_diagnostic.csv'):
  if a['primary']=='True'or int(a['extra'])!=0:continue
  c=byname[a['clock']];x=raw[a['clock']];z=min(v['n']for v in json.loads(x['details']))
  ratio=int(a['gcd_cycles'])/int(a['divider']);p=ratio*c.p
  assert abs(p-float(a['p_days']))<1e-6
  t0=c.t0_bjd+c.p*z;v00=c.v00+2*z*c.v01+z*z*c.v11;v01=ratio*(c.v01+z*c.v11);v11=ratio*ratio*c.v11
  name=a['clock']+'_alias_'+a['divider']
  forecasts.append(dict(clock=name,parent=a['clock'],tic=c.tic,hz=a['hz'],flux=float(a['flux']),p=p,t0_bjd=t0,hours=c.hours,depth_ppm=c.depth_ppm,v00=v00,v01=v01,v11=v11))
  for n in range(math.ceil((2451180.-t0)/p),1+math.floor((2462503.-t0)/p)):
   epochs.append(dict(clock=name,cycle=n,BJD_TDB=t0+n*p,timing_sigma_d=math.sqrt(v00+2*n*v01+n*n*v11)))
 return pd.DataFrame(forecasts),pd.DataFrame(epochs)
