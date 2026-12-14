"""Discovery-only fold checks at integer harmonics, excluding the proposed events."""
from evidence import *
def check(k,i,source):
 s=load(BASE/source/f'{k}.json');u=s['dip'][i-1]
 p,e,d=u['P'],u['E'],u['d'];subset=prepare(k,extra=[(p,e,8.*d)])
 full=prepare(k);results=[]
 for n in sorted(set(range(2,13))|set(v for v in (15,17,19,23,38,47)if p/v>6.*d)):
  period=p/n
  if period<5.2*d:continue
  for dw in sorted({d,max(LC*1.5,d*n**(-1./3.))}):
   w=dict(u,P=period,d=dw)
   ext=observations(subset,w)
   assert all(abs(residual(v['t'],p,e))>2.6*d for v in ext)
   m=measure(ext)
   results.append(dict(factor=n,period=period,d=dw,**m))
   if n in [2,3,4,7,19,47]or abs(m.get('safe_z',0.))>2.9:
    print(k,n,round(dw*24.,2),m['events'],*[round(m.get(t,0.),2)for t in ('mean','nominal','safe_z','sap_z')],flush=True)
 # Compare the adjacent cycles at modest rational multiples.
 path=BASE/'stress'/f'{k}_{i}_{source}_aliases.json'
 path.write_text(json.dumps(dict(trial=u,source=s['discovery_arrays'],extra_events=results),indent=1,allow_nan=False)+'\n')
if __name__=='__main__':
 for z in sys.argv[1:]:
  k,i,s=z.split(',');check(int(k),int(i),s)
