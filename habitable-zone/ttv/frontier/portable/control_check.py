"""Compare blind and catalog-centered control measurements on discovery only."""
from evidence import *
def check(source=BASE/'scan',disk=None,dest=BASE/'controls.json'):
 rows,_=allocation();out=[]
 for k,v in rows.items():
  if v['category']!='control':continue
  s=load(source/f'{k}.json');u=controls(v,s);assert u==s['control']
  values=prepare(k,disk)
  q=measure(observations(values,dict(P=u['P'],E=u['E'],d=u['d'],sign=1)))
  p=s['dip'][u['rank']-1]if u['rank']else None
  top=s['dip'][0]if s['dip']else None
  fitted=measure(observations(values,p))if p else {}
  y=s['bright'][0]
  diag=dict(offset_d=float(residual(y['E'],u['P'],u['E'])/u['d']),relative_period=float(y['P']/u['P']-1.),brightness=measure(observations(values,y)))
  out.append(dict(KIC=k,positive=u,measured=fitted,catalogue_center=q,highest=top,brightest=y,diagnostic=diag))
  print(k,u['name'],u['rank'],p and round(p['P'],7),q.get('events'),round(q.get('nominal',0),2),round(q.get('safe_z',0),2),round(y['rank'],2),round(diag['offset_d'],2))
 dest.write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':check()
