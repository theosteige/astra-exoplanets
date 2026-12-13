"""Post hoc normalization of duplicate catalog masks for the known-planet controls.
This does not alter discovery runs, test scores, or the original benchmark.
"""
from search import *
from check_controls import summarize
def corrected():
 stars,sets,eps=info();rows=[]
 old=pd.read_csv('controls.csv');c=pd.read_csv('control_summary.csv')
 for r in c.itertuples(index=False):
  k=old[old.tic==r.tic]
  target=next((x for x in eps[r.tic] if abs(x.p/r.period-1)<1.e-6),None)
  if target is None:rows.append(k);continue
  if not np.isfinite(target.width):rows.append(k);continue
  def duplicate(x):
   mult=round(x.p/target.p)
   return mult>=2 and abs(x.p/target.p-mult)<.003 and abs(phase(x.e,target.p,target.e))<.65*target.width/24.
  drop=[x for x in eps[r.tic]if duplicate(x)]
  if not drop:rows.append(k);continue
  original=eps[r.tic]
  eps[r.tic]=[x for x in eps[r.tic]if not duplicate(x)]
  try:
   q,seq=runone(r.tic,'archive',k.unmask.iloc[0],True)
  finally:eps[r.tic]=original
  print(r.tic,r.host,'duplicates',[(x.source,x.p)for x in drop],'leading',[(round(s['p'],6),s['sign'],int(s['n']))for s in q[:2]],flush=True)
  rows.append(pd.DataFrame(q))
 pd.concat(rows,ignore_index=True).to_csv('controls_corrected.csv',index=False)
 summarize('controls_corrected.csv','control_corrected_summary.csv')
if __name__=='__main__':corrected()
