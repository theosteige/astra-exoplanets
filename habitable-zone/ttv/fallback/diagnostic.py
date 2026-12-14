"""Common-date, rotation and same-template controls for discovery peaks only."""
from checkpoint import *
from astropy.timeseries import LombScargle
import warnings
def periods(data):
 # No interpolation over quarter gaps. Remove scale and winsorize persistent flares.
 t=np.concatenate([x[1]for x in data]);y=np.concatenate([np.clip(y,-5*mad(y),5*mad(y))for _,t,y,*etc in data])
 f,p=LombScargle(t,y,fit_mean=True).autopower(minimum_frequency=1./180.,maximum_frequency=4.,samples_per_peak=5)
 pos=[]
 for i in np.argsort(-p)[:3000]:
  if np.isfinite(p[i])and all(abs(f[i]-v['f'])>.002 for v in pos):pos.append(dict(P=float(1./f[i]),f=float(f[i]),power=float(p[i])))
  if len(pos)>=12:break
 return pos
def run(root):
 results=[];memo={};lookup=allocation()[0]
 shortlist=rows(root/'evidence_stress.csv')
 # The stress control is always measured at the known flux modulation.
 stars={int(x['KIC'])for x in shortlist}|{7341653}
 def get(k):
  if k not in memo:memo[k]=prepare(k,root/'derived')
  return memo[k]
 spin={str(k):periods(get(k))for k in sorted(stars)}
 for x in shortlist:
  k=int(x['KIC']);r=lookup[k];assert int(r['science'])
  u=load(root/f'scan/{k}.json')[x['group']][int(x['idx'])]
  ev,fit=safe(get(k),u)
  comparisons={e['n']:[]for e in ev}
  for other in sorted(lookup):
   if other==k:continue
   for e in observations(get(other),u):
    if e['n']in comparisons:comparisons[e['n']].append([other,e['q'],e['signal']])
  common=[]
  for e in ev:
   a=comparisons[e['n']]
   assert all(q==e['q']for _,q,_ in a)
   sig=[z for _,_,z in a];pos=sum(z>2.7 for z in sig);neg=sum(z< -2.7 for z in sig)
   med=float(np.median(sig))if a else 0.
   flag=len(a)>=8 and (pos>=3 or med>.92)
   common.append(dict(n=e['n'],same=pos,inverted=neg,median=med,flag=bool(flag),comparisons=a))
  cut={q['n']for q in common if q['flag']}
  robust=measure([e for e in ev if e['n']not in cut])
  al=[]
  for harmonic in [2,3,4,5]:
   # A shorter period would produce additional events in other phase slots.
   pr=dict(u,P=u['P']/harmonic)
   more=[e for e in observations(get(k),pr)if e['n']%harmonic!=0]
   al.append(dict(ratio=harmonic,result=measure(more)))
  shadow=measure(observations(get(k),dict(u,E=u['E']+.50*u['P'])))
  close=[]
  for h in spin[str(k)]:
   for div in [1,2,3,4]:
    mul=round(div*u['P']/h['P'])
    if mul and abs((mul/div)*h['P']/u['P']-1.)<.0015:close.append(dict(period=h['P'],power=h['power'],mul=mul,div=div))
  accepted=x['gate']=='True' and robust.get('nominal',0.)>=5.35 and robust.get('sap_z',0.)>=4.50 and robust.get('events',0)>=5
  results.append(dict(key=x['key'],comparison=common,waived=len(cut),after=robust,review=bool(accepted),shorter=al,secondary=shadow,spin=close))
 (root/'diagnostic.json.gz').write_bytes(gzip.compress(json.dumps(dict(spin=spin,results=results),allow_nan=False,separators=(',',':')).encode(),mtime=0))
 print('diagnostics',len(results),'review',sum(x['review']for x in results),'common dates',sum(x['waived']for x in results))
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
