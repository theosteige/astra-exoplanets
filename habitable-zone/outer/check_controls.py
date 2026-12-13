"""Score the recovered positive controls against the catalog, including time support.
Using an unmasked catalog ephemeris is a pipeline check, not a blind detection.
"""
import csv,math
def read(name):
 with open(name)as f:return list(csv.DictReader(f))
def summarize(source='controls.csv',output='control_summary.csv'):
 controls=read(source);cat=read('catalog.csv')
 out=[]
 for tic in dict.fromkeys(int(x['tic'])for x in controls):
  q=[x for x in controls if int(x['tic'])==tic]
  period=float(q[0]['unmask'])
  if tic==447061717:p,e,w,name=44.981713,3016.18736,3.3,'TOI-1231 c (Skydex candidate)'
  else:
   known=next(x for x in cat if int(x['tic'])==tic and x['source']=='planet' and abs(float(x['p'])/period-1)<.001)
   p,e,w,name=float(known['p']),float(known['e']),float(known['width']),known['name']
  pos=[x for x in q if float(x['sign'])>0];neg=[x for x in q if float(x['sign'])<0]
  def aligned(x):
   return max(abs(math.remainder(float(x[k])-e,p)) for k in ['first','last'])<w/24.*.65
  match=[i for i,x in enumerate(pos)if abs(float(x['p'])/p-1.)<.0015 and aligned(x)]
  pair=[i for i,x in enumerate(pos)if aligned(x)]
  m=match[0]if match else pair[0]if pair else None
  r=pos[m]if m is not None else {}
  out.append(dict(tic=tic,host=name,period=p,t0_btjd=e,window_h=w,visits=q[0]['visited'],top_p=pos[0]['p'],top_z=pos[0]['z'],brightening_z=neg[0]['z']if neg else '',match='period+endpoints'if match else'endpoint alias'if pair else'missed',rank=m+1 if m is not None else '',picked_p=r.get('p',''),picked_z=r.get('z',''),picked_n=r.get('n','')))
 with open(output,'w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
 for x in out:print(x['tic'],x['host'],x['match'],x['rank'],x['picked_n'])
if __name__=='__main__':summarize()
