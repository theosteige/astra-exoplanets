"""Timing sensitivity after the nominal ground test. No recentering changes a decision."""
from spec_test import *
def run():
 c=clocks()[0];assert c.clock=='dip_1'
 seq=ground_data();rows=[]
 for f,ok,t0,y0,cad,wn in seq:
  if not f.startswith('lc_muscat3_20230919_'):continue
  assert ok
  n=125;predict=c.t0_bjd+n*c.p;sg=(c.v00+2*n*c.v01+n*n*c.v11)**.5
  g=abs(phase(t0,.71912603,2459790.58344))>.85*.456/24.
  t=t0[g];y=y0[g]
  for delta in np.linspace(-5.,5.,41):
   mid=predict+delta*sg
   desc,C=window(t,y,cad,wn,mid,c.hours/24.)
   assert C is not None
   grid=np.linspace(-2.,2.,161)*c.depth_ppm;ll=triage.delta(C,grid)
   rows.append(dict(file=f,offset_sigma=delta,offset_min=delta*sg*1440.,center_BJD=mid,**desc,**estimate(ll,grid)))
 a=pd.DataFrame(rows);a.to_csv(S/'mu3_timing_stress.csv',index=False)
 print(a.groupby('file').agg(least_negative_dln=('dln_fixed','max'),worst_cover=('cover','min'),worst_wing=('wing','min'),max_z=('z_expected','max')).to_string())
if __name__=='__main__':run()
