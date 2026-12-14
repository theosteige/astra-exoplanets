"""Signed in-sample K2SFF and PDCSAP tests of EVEREST clock candidates.

No reserve observations may enter. This code uses the primary split with
all discovered trial signs retained and the already-selected PDCSAP subset.
"""
from rescued_scan import *
import everest_fetch as eve,pdc
from c5_sensitivity import event_windows,stat2
from depth_stress import save

DEST=Path('findings/everest')
def seq(curves):
 out=[]
 for c,t,y,m in curves:
  if len(y)<220:continue
  sig=max(8.,mad(np.diff(y)[np.diff(t)<1.45*CAD])/math.sqrt(2.))
  out.append((c,t,y,sig))
 return out
def window(ds,v):
 w=event_windows(ds,v,degree=1,bound=4.,preserve=False);q,ev=stat2(w,v)
 return q,ev
def inputs():
 trial=defaultdict(list)
 for q in csv.DictReader((DEST/'reset.csv').open()):
  if q['control']:continue
  e=int(q['epic'])
  if not(.23<float(q['rp'])<2.85)or float(q['max_single'])>.79:continue
  if float(q['z1'])<4. or float(q['drop1'])<1.1:continue
  trial[e].append(q)
 return trial
def run():
 table=[];events=[];a=sample();pc=pdc.pdc_sample()
 for e,entries in inputs().items():
  r=eve.roster()[e];assert a[e].train==r.train
  ds={'SFF':seq(raw(r))}
  if e in pc:ds['PDC']=seq(pdc.products(r))
  x=json.loads(gzip.decompress(path('everest',e).read_bytes()))
  for row in entries:
   match=[u for u in x['eval']if u['v']['period']==float(row['p'])and u['v']['first']==float(row['first'])and int(u['v']['sign'])==int(row['sign'])]
   if not match:continue
   v=match[0]['v'];key=dict(epic=e,tid=r.tid,sign=v['sign'],p=v['period'],first=v['first'],d=v['duration'])
   results={'FCOR':window(seq(eve.curves(e)),v),**{tag:window(data,v)for tag,data in ds.items()}}
   usable={k:q for k,(q,ev)in results.items()if q}
   if 'FCOR'not in usable or 'SFF'not in usable:continue
   info={}
   for tag in ['FCOR','SFF','PDC']:
    q=usable.get(tag,{})
    for k in ['z','drop','n','depth','chi','worst','rms','sign_ok']:
     info[f'{tag}_{k}']=q.get(k)
   z=min(q['z']for q in usable.values());worst=max(q['chi']for q in usable.values())
   dr=min(q['drop']for q in usable.values());n=min(q['n']for q in usable.values())
   score=.55*z+.45*dr-.45*(n==2)-max(0.,math.sqrt(worst)-1.6)
   table.append(dict(**key,rp=float(row['rp']),flux=float(row['flux']),guard=float(row['z1']),minimum=z,drop=dr,worst_chi=worst,n=n,score=score,**info))
   for tag,(q,ev)in results.items():
    events.extend(dict(**key,source=tag,**r)for r in ev)
 table.sort(key=lambda r:-r['score'])
 save(DEST/'cross_reductions.csv',table)
 for sg in [1,-1]:
  print('Polarity',sg,'trials',sum(q['sign']==sg for q in table),flush=True)
  for multi in (True,False):
   seen=set()
   for row in table:
    if row['epic']in seen or row['sign']!=sg or (row['n']>2)!=multi:continue
    if row['rp']>2.55 or row['worst_chi']>6.:continue
    print(row['epic'],row['n'],*[round(row[k],3)for k in 'p rp flux minimum drop worst_chi score'.split()],flush=True)
    seen.add(row['epic'])
    if len(seen)>=8:break
 top={(r['epic'],r['p'],r['sign'])for r in table if r['score']>4.5 and r['worst_chi']<6.}
 wanted=[v for v in events if (v['epic'],v['p'],v['sign'])in top]
 if wanted:save(DEST/'cross_events.csv',wanted)
if __name__=='__main__':run()
