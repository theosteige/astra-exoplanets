"""Contrast signed FCOR clocks with contemporaneous SFF (PDC when available).

The tools from the earlier discovery search are imported unchanged. The old
pilot and the continuation have separate source checks, files, and outputs.
A score here never constitutes a calibrated detection probability.
"""
import sys,math,io,csv,pathlib,json,numpy as np
from collections import Counter
import continuation_fetch as repeats
import everest_fetch as controls
from reset_guard import all_windows
from rescued_scan import run_one, quality
from rescued_compare import seq,window
from search import raw, CAD, mad
from depth_stress import save
from shortlist import closest
from acquire import D,sha
import pdc

def runs(src,e):
 res=[]
 for c in src.roster()[e].train:
  p,m=src.source(e,c)
  with np.load(p,allow_pickle=False)as d:t,f,q=d['t'],d['f'],d['q']
  live=np.isfinite(f)&(f>0)&((q&1130799)==0)
  tt=t[live];y=(f[live]/np.median(f[live])-1.)*1.e6
  if len(tt)<200:continue
  jumps=t[(q&1572864)!=0]
  edges=.5*(tt[:-1]+tt[1:])[np.diff(tt)>1.5*CAD]
  gap=np.unique(np.r_[jumps,edges])
  sig=max(8.,mad(np.diff(y)[np.diff(tt)<1.5*CAD])/math.sqrt(2.))
  res.append((c,tt,y,sig,gap,q[live]))
 return res

def positives(dest):
 refs=list(csv.DictReader((D/'history.csv').open()));rows=[]
 for e,r in controls.roster().items():
  if not r.control:continue
  x=run_one(controls,r)
  for v in refs:
   if v['epic']!=str(e)or v['disposition']!='CONFIRMED'or v['default_flag']!='1'or not v['pl_orbper']:continue
   a=[z for z in x['hits']if abs(z['period']/float(v['pl_orbper'])-1.)<.003 and (not v['pl_tranmid']or closest(z,v)[1]<z['duration'])]
   rows.append(dict(epic=e,name=v['pl_name'],ref=v['pl_orbper'],positive=any(u['sign']>0 for u in a),negative=any(u['sign']<0 for u in a)))
 print('Published windows',len(rows),'dimming',sum(r['positive']for r in rows),'brightening',sum(r['negative']for r in rows),flush=True)
 save(dest/'controls.csv',rows)

def compare(datasets,v,guard,r):
 results={label:window(data,v)for label,data in datasets.items()}
 good={k:q for k,(q,ev)in results.items()if q}
 if 'FCOR'not in good or 'SFF'not in good:return None,[]
 key=dict(epic=r.epic,tid=r.tid,sign=v['sign'],p=v['period'],first=v['first'],d=v['duration'])
 info={};evrows=[]
 for tag in ('FCOR','SFF','PDC'):
  q=good.get(tag,{})
  for k in ('z','drop','n','depth','chi','worst','rms','sign_ok'):info[f'{tag}_{k}']=q.get(k)
  if q:evrows.extend(dict(**key,source=tag,**ev)for ev in results[tag][1])
 z=min(q['z']for q in good.values());worst=max(q['chi']for q in good.values())
 dr=min(q['drop']for q in good.values());n=min(q['n']for q in good.values())
 # The previous common-reduction score with no extra reward for extra pipelines.
 score=.55*z+.45*dr-.45*(n==2)-max(0.,math.sqrt(worst)-1.6)
 row=dict(**key,rp=guard['rp'],flux=guard['flux'],guard=guard['z1'],minimum=z,drop=dr,worst_chi=worst,n=n,score=score,**info)
 return row,evrows

def scan(stage='everest2'):
 if stage=='nearby':
  import nearby_fetch as src
  reduction=src.sff
 elif stage=='everest2':
  src=repeats;reduction=raw
 else:raise ValueError(stage)
 dest=pathlib.Path('findings')/stage
 receipts=list(csv.DictReader((src.OUT/'receipts.csv').open()))
 statuses={(int(q['epic']),int(q['camp'])):q for q in receipts}
 assert set(statuses)=={(e,c)for e,r in src.roster().items()for c in r.train}
 if stage=='nearby':
  alternate=list(csv.DictReader((src.OUT/'sff_receipts.csv').open()))
  assert len(alternate)==len(statuses)
  for aq in alternate:
   e,c=int(aq['epic']),int(aq['camp']);assert (e,c)in statuses
   sm=src.get(e,c,False)[1]
   for k in ('status','sha256','url'):assert aq[k]==sm[k]
 positives(dest)
 ledger=[];clocks=[];checks=[];events=[];comp=[];evcomp=[]
 for i,(e,r)in enumerate(src.roster().items()):
  if i%50==0:print('Searching',i,len(src.roster()),len(comp),'trials',flush=True)
  for c in r.train:
   receipt=src.source(e,c)[1]
   for k in ('status','sha256','url'):assert statuses[e,c][k]==receipt[k]
  if any(statuses[e,c]['status']!='available'for c in r.train):continue
  x=run_one(src,r)
  ledger.append(dict(epic=e,ntrain=len(x['visits']),nhits=len(x['hits']),checked=len(x['eval'])))
  data=None;datasets=None
  for b in x['eval']:
   a=quality(x,b);v=b['v'];clocks.append(a)
   if a['r']>2.85 or a['dr']>1.35 or a['hz']=='edge' or a['score']<2.8:continue
   if data is None:data=runs(src,e)
   q,ev=all_windows(data,v)
   if not q:continue
   z=dict(epic=e,tid=r.tid,sign=int(v['sign']),first=v['first'],p=v['period'],d=v['duration'],base_score=a['score'])
   rad=109.076*r.r*math.sqrt(max(q['depth1'],0.)*1.e-6)
   s=r.lum/((v['period']/365.256)**(4/3)*r.mass**(2/3))
   checks.append(dict(**z,**q,rp=rad,flux=s));events.extend(dict(**z,**o)for o in ev)
   if not .23<rad<2.85 or q['max_single']>.79 or q['z1']<4. or q['drop1']<1.1:continue
   if datasets is None:
    datasets={'FCOR':seq(src.curves(e)),'SFF':seq(reduction(r))}
    if stage=='everest2' and e in pdc.pdc_sample():datasets['PDC']=seq(pdc.products(r))
   row,evrows=compare(datasets,v,checks[-1],r)
   if row:
    comp.append(row)
    if row['score']>4.5 and row['worst_chi']<6.:evcomp.extend(evrows)
 clocks.sort(key=lambda r:-r['score']);comp.sort(key=lambda r:-r['score'])
 for name,rows in [('inventory',ledger),('trials',clocks),('reset',checks),('reset_events',events),('cross_reductions',comp),('cross_events',evcomp)]:
  if rows:save(dest/(name+'.csv'),rows)
 print('Discovery hosts',len(ledger),'fitted trials',len(clocks),'guarded',len(checks),'overlapping pipelines',len(comp))
 for sg in (1,-1):
  print('Polarity',sg,'trials',sum(q['sign']==sg for q in comp))
  for multi in (True,False):
   seen=set()
   for row in comp:
    if row['epic']in seen or row['sign']!=sg or (row['n']>2)!=multi:continue
    if row['rp']>2.55 or row['worst_chi']>6.:continue
    print(row['epic'],row['n'],*[round(row[k],3)for k in 'p rp flux minimum drop worst_chi score'.split()],flush=True)
    seen.add(row['epic'])
    if len(seen)>=6:break
if __name__=='__main__':scan(*sys.argv[1:])
