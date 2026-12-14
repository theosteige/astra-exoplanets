"""Specific alternative diagnostics on discovery only, using disjoint intervals at the shorter clock."""
from evidence import *
from verify_score import quarter,phasebank,summarize
def investigate(k):
 u=load(BASE/'primary'/f'{k}.json')['dip'][0]
 p,e,d=u['P'],u['E'],u['d'];data=prepare(k)
 subsets=prepare(k,extra=[(p,e,8*d)])
 out=dict(KIC=k,trial=u,groups={},offset={},long={})
 for n in [2,3,4]:
  for duration in [d,d*n**(-1./3.)]:
   y=dict(u,P=p/n,d=duration)
   events=observations(subsets,y)
   assert all(v['n']%n!=0 and abs(residual(v['t'],p,e))>=4.*d for v in events)
   groups={str(i):measure([v for v in events if v['n']%n==i])for i in range(1,n)}
   aggregate=measure(events)
   out['groups'][f'{n}_{duration:.5f}']=dict(groups=groups,aggregate=aggregate)
   if n==4:print(k,'quarter-period',duration,[(i,round(v.get('safe_z',0.),2),round(v.get('mean',0.),1))for i,v in groups.items()],'all',round(aggregate['safe_z'],2))
 for w in [3.1,5.,8.,12.]:
  shifted={}
  for i in [-1,0,1]:
   x=dict(u,E=e+i*d);events=observations(data,x,w,2)
   shifted[str(i)]=measure(events)
  out['offset'][str(w)]=shifted
  print(k,'widths',w,'z',[(i,round(v.get('safe_z',0.),2))for i,v in shifted.items()])
 for n in [2,3]:
  out['long'][str(n)]={str(i):measure(observations(data,dict(u,P=n*p,E=e+i*p)))for i in range(n)}
 g=BASE/'stress'/f'{k}_alternatives.json'
 if not g.exists():atomic(g,(json.dumps(out,indent=1,allow_nan=False)+'\n').encode())
 else:assert load(g)==out
if __name__=='__main__':
 for k in [4570168,5357887,10844754]:investigate(k)
