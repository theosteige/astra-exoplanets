"""Sensitivity-only scenarios, independent of this cohort's photometry."""
from rank import *
import power
def run():
 rows=[s for s in csv.DictReader((D/'ranking.csv').open())if s['select']=='True'and s['KIC']!='5689121']
 cal=power.metadata();results={}
 for label in ['Gaia','IR']:
  out=[]
  for v in rows:
   z=dict(v)
   if label=='IR'and v['IR_R']:
    z['R']=float(v['IR_R']);z['M']=float(v['IR_M'])
    z['venus'],z['greenhouse'],z['maxgreen'],z['mars']=hz(float(v['Te']),z['M'],z['R'])
    z['Rlim']=v['optimistic']
   out.append(power.trial(z,cal))
  agg=power.summary(out)
  results[label]=dict(summary=agg,stars=out)
  print(label,'n',agg['N'],'q',agg['quarters'],[(f,round(agg['rates'][f]['lambda_rocky'],5),round(agg['rates'][f]['lambda_planning'],5))for f in ['low','base','high']])
 p=D/'scenario.json'
 if p.exists():assert load(p)==results
 else:save(p,results)
if __name__=='__main__':run()
