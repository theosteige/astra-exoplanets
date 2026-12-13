"""Post-screen, full S75 phase comparison. No clock or test status is changed."""
from spec_test import *
def run():
 d=check();obs=pd.DataFrame({'sector':[75]});rows=[];counts=[]
 for c in clocks():
  (a,b,sc),used=t.series(c,obs,d);r=t.row(c)
  primary=t.evaluate(a,r)
  assert primary and used=='75/cutout'
  p=t.phasecheck(a,r,primary)
  for k,n,df,dr in p.pop('all_shifts'):
   rows.append(dict(clock=c.clock,phase_index=k,events=n,dln_fixed=df,dln_reversed=dr))
  counts.append(dict(clock=c.clock,events=primary['nvis'],dln_fixed=primary['dln_fixed'],**p))
  print(c.clock,primary['nvis'],p,flush=True)
 pd.DataFrame(rows).to_csv(S/'s75_all_shifts.csv',index=False)
 pd.DataFrame(counts).to_csv(S/'s75_shift_summary.csv',index=False)
if __name__=='__main__':run()
