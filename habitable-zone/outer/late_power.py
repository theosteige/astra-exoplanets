"""Conditional recovery diagnostics at fixed visit coverage. No adjustment of the primary decisions."""
from types import SimpleNamespace
import json
import numpy as np
import pandas as pd
import late_lock as ll
def support(z,r):
 return bool(z and r and z['dln_fixed']>=4. and z['dln_minus']<0. and z['zc']>=4. and r['dln_fixed']>0 and r['zc']>=2.5 and z['cover']>=.70 and z['side']>=.15)
def implant(seq,row):
 out={}
 for sec,(t,y,cad,wn)in seq.items():
  phase=t-row.epoch;phase-=row.p*np.rint(phase/row.p)
  d=row.hours/24.;w=(.135**2+(cad/d)**2)**.5
  model=np.clip((.435+.5*w-np.abs(phase)/d)/w,0.,1.)
  out[sec]=(t,y-row.sign*row.depth*model,cad,wn)
 return out
def run():
 ll.setup()
 assert (ll.H/'tests_scored.csv').is_file()
 trial,visits,lock,stars,sets=ll.test.readlock();samples=[];summary=[]
 for c in trial[trial.type!='control'].itertuples(index=False):
  sel=visits[visits.clock==c.clock].copy()
  (primary,_,paired),used=ll.test.series(c,sel,lock)
  row=ll.test.row(c);d=c.hours/24.;lower=[];upper=[]
  for event in sel.itertuples(index=False):
   if event.sector not in primary:continue
   times=primary[event.sector][0]
   center=row.epoch+event.cycle*row.p
   lower.append(times[0]+.5*d-center);upper.append(times[-1]-.5*d-center)
  records=[]
  if lower and max(lower)<min(upper):
   for j in range(1,256):
    delta=max(lower)+(min(upper)-max(lower))*j/256.
    if abs(delta)<4.2*d or abs(delta)>row.p*.49:continue
    x=SimpleNamespace(**vars(row));x.epoch+=delta
    a=ll.scorer.declared(primary,x,sel);b=ll.scorer.declared(paired,x,sel)
    z=ll.test.evaluate(a,x);r=ll.test.evaluate(b,x)
    i=ll.test.evaluate(implant(a,x),x);k=ll.test.evaluate(implant(b,x),x)
    rec=dict(clock=c.clock,index=j,offset_d=delta,observed=z.get('nvis',0),covered=bool(z and r and z['cover']>=.70 and z['side']>=.15),null_pass=support(z,r),injected_pass=support(i,k),null_gain=z.get('dln_fixed'),injected_gain=i.get('dln_fixed'),null_z=z.get('zc'),injected_z=i.get('zc'))
    samples.append(rec);records.append(rec)
  q=dict(clock=c.clock,scheduled=len(sel),samples=len(records),covered=sum(r['covered']for r in records),null_pass=sum(r['null_pass']for r in records),injected_pass=sum(r['injected_pass']for r in records))
  print(q,flush=True);summary.append(q)
 pd.DataFrame(samples).to_csv(ll.D/'injection_offsets.csv',index=False)
 pd.DataFrame(summary).to_csv(ll.D/'injection_summary.csv',index=False)
if __name__=='__main__':run()
