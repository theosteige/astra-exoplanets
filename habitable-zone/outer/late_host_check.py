"""Post-screen diagnosis on the already acquired S67 visit. No acquisition or registration changes."""
import json
from types import SimpleNamespace
import pandas as pd,numpy as np
import late_lock as ll
def run():
 ll.setup();assert (ll.H/'tests_scored.csv').is_file()
 classes,visits,lock,stars,schedule=ll.test.readlock()
 c=next(q for q in classes.itertuples(index=False)if q.tic==341405597 and q.type=='dip')
 sel=visits[visits.clock==c.clock];assert len(sel)==1 and sel.sector.iloc[0]==67
 (a,_,sc),used=ll.test.series(c,sel,lock);assert used=='67/qlp'
 width=sel.timing_sigma_d.iloc[0];table=[]
 for units in np.linspace(-3.,3.,25):
  r=ll.test.row(c);r.epoch+=units*width
  p=ll.test.evaluate(ll.scorer.declared(a,r,sel),r);q=ll.test.evaluate(ll.scorer.declared(sc,r,sel),r)
  table.append(dict(sigma=units,delta_min=units*width*1440.,z=p.get('zc'),gain=p.get('dln_fixed'),fit_ppm=p.get('depthgp'),sd_ppm=p.get('sgp'),raw_z=q.get('zc'),raw_gain=q.get('dln_fixed'),cover=p.get('cover')))
 x=pd.DataFrame(table);x.to_csv(ll.D/'s67_timing.csv',index=False)
 print('timing sensitivity',x.gain.max(),x.raw_gain.max(),x.z.max(),x.cover.min())
 h=stars[c.tic];known=next(y for y in ll.lb.records('catalog.csv')if y['tic']==str(c.tic)and y['source']=='planet'and y['name']==h['name'])
 dep=1.e6*(float(h['rp'])/(109.08*float(h['rad'])))**2
 ctrl=SimpleNamespace(tic=c.tic,type='control',p=float(known['p']),t0_bjd=float(known['e'])+2457000.,hours=float(known['width']),depth_ppm=dep)
 (a,_,sc),used=ll.test.series(ctrl,sel,lock);assert used=='67/qlp'
 model=ll.test.row(ctrl);nominal=ll.test.row(c)
 # Assess all published inner-planet crossings except any sharing the proposed event's timing window.
 def separate(seq):
  out={}
  for sec,(t,y,cad,wn)in seq.items():
   keep=np.abs(t-(nominal.epoch+sel.cycle.iloc[0]*nominal.p))>2.05*nominal.hours/24.
   out[sec]=(t[keep],y[keep],cad,wn)
  return out
 events=[];summary=[]
 for key,v in [('primary',a),('comparison',sc)]:
  z=ll.test.evaluate(separate(v),model)
  component=json.loads(z.pop('details'))
  for row in component:events.append(dict(aperture=key,**row))
  summary.append(dict(aperture=key,**vars(ctrl),**z))
  print('published inner',key,z['nvis'],z['zc'],z['dln_fixed'],z['depthgp'],z['sgp'],sum(e['dln']>0 for e in component))
 pd.DataFrame(events).to_csv(ll.D/'s67_inner_events.csv',index=False)
 pd.DataFrame(summary).to_csv(ll.D/'s67_inner.csv',index=False)
if __name__=='__main__':run()
