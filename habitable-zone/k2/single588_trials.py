"""Signed transit sensitivity tests for the campaign-wide transit filter."""
from single588_test import *
from optics_plan import csv_bytes
import json
DEVFILE=ROOT/'dev_scan.json'
def injected(data,grid,center,sign,amplitude=1.):
 a=add_transit(data,center,sign,amplitude)
 scores,scan_result=scan(a,grid)
 r=brief(scan_result[sign])
 j=int(np.argmin(abs(grid-center)))
 viewed=all(scores[tag].ok[j]for tag in RED[:3])
 return dict(injected_bkjd=float(center),amplitude=float(amplitude),visible=bool(viewed),
   dt_min=float((r['t']-center)*1440.),recovered=bool(r['pass_gate']and abs(r['t']-center)<.040),**r)
def check():
 data=c6();scores,r=scan(data,DEV)
 doc=dict(campaign=6,epic=E,method='development sample, no held-out significance',scans=r,
  calibration={k:dict(noise=v.sigma,scale=v.scale)for k,v in scores.items()})
 pin(DEVFILE,(json.dumps(doc,indent=2,allow_nan=False)+'\n').encode())
 # Compare exact sign reversal, including the clipping, depth and consistency
 # filters. The selected signed scan and corresponding mirrored result agree.
 _,reverse=scan({k:(t,-f)for k,(t,f)in data.items()},DEV)
 for i in (-1,1):
  a=brief(r[i]);b=brief(reverse[-i])
  assert a['pass_gate']==b['pass_gate']and a['t']==b['t']and abs(a['z']-b['z'])<1.e-8
 print('Sign symmetry verified',flush=True)
def c6_trials():
 data={k:(t[abs(t-2411.288)>.30],f[abs(t-2411.288)>.30])for k,(t,f)in c6().items()}
 trial=np.random.default_rng(SEED).uniform(2384.48,2463.35,24)
 rows=[]
 for c in trial:
  for s in [1,-1]:
   r=injected(data,DEV,c,s)
   rows.append(r)
  print(f'{c:.4f}',*(str((a['visible'],a['recovered'],round(a['z'],1)))for a in rows[-2:]),flush=True)
 pin(ROOT/'dev_injections.csv',csv_bytes(rows))
 for s in (1,-1):
  m=[u for u in rows if u['sign']==s]
  print('Injected',s,len(m),'covered',sum(a['visible']for a in m),'detected',sum(a['recovered']for a in m))
if __name__=='__main__':check();c6_trials()
