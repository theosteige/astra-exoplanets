"""C6-only admissible short periods and rotation challenge."""
from single588_test import *
from optics_plan import csv_bytes
EPOCH=2411.2880763767225
def run():
 data=c6();fit={tag:project(*data[tag],DEV)for tag in RED}
 # At each period preceding and following conjunctions in the data must agree.
 # A hard prediction conflicts where at least two of three correlated products
 # have a 3-standard-error upper depth limit below 70% of the reference.
 def at(t):
  j=np.clip(np.rint((t-DEV[0])/STEP).astype(int),0,len(DEV)-1)
  use=(t>=2384.48)&(t<=2463.35)
  good=np.stack([fit[k].ok[j]&use for k in RED[:3]])
  z=np.stack([fit[k].z[j]for k in RED[:3]])
  upper=np.stack([(fit[k].d[j]+3*fit[k].sd[j])/REFERENCE[k]for k in RED[:3]])
  enough=good.sum(axis=0)>=2
  conflict=((upper<.7)&good).sum(axis=0)>=2
  signed=np.where(enough,np.median(z,axis=0),np.nan)
  return use,enough,conflict,signed
 period=np.arange(20.,52.1,.002);coverage=[]
 for k in (-1,1,2):
  coverage.append(at(EPOCH+k*period))
 n,visible,conflict,z=[np.stack(col)for col in zip(*coverage)]
 threshold=[20.,22.145,30.,40.,50.,52.1]
 rows=[]
 for lo,hi in zip(threshold,threshold[1:]):
  ix=(period>=lo)&(period<hi)
  rows.append(dict(start=lo,stop=hi,n=int(ix.sum()),fraction_sampled=np.mean(visible[:,ix].any(axis=0)),fraction_conflict=np.mean(conflict[:,ix].any(axis=0)),
   best_extra_z=np.nanmax(z[:,ix]),n_any_median_z_above_3=int(np.sum(np.nan_to_num(z[:,ix]).max(axis=0)>3.))))
 pin(F/'short_periods.csv',csv_bytes(rows))
 rotation=pd.read_csv(F/'rotation.csv').groupby('source').first()
 rows=[]
 for source,r in rotation.iterrows():
  for multiple in (-.5,.5,1.,1.5):
   t=EPOCH+r.period*multiple
   use,enough,conflict,z=at(np.array([t]));j=np.argmin(abs(DEV-t))
   row=dict(source=source,period=r.period,phase=multiple,epoch=t,covered=bool(enough[0]),median_z=z[0],conflict=bool(conflict[0]))
   row.update({k:(q.z[j]if q.ok[j]else None)for k,q in fit.items()})
   rows.append(row)
 pin(F/'rotation_checks.csv',csv_bytes(rows))
 print('Uncovered period hypotheses are retained as a sensitivity issue.')
if __name__=='__main__':run()
