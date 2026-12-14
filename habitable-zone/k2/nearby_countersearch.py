"""Start from K2SFF instead of FCOR to find candidates lost to FCOR artifacts.

All campaign assignments are identical to the first nearby pass. For both
polarities, measure the K2SFF clocks on FCOR where usable. Reversing the
discovery order is a sensitivity check on the same photons.
"""
import csv,json
from pathlib import Path
import numpy as np
import nearby_fetch as cohort
import everest_fetch as controls
from rescued_scan import run_one,quality
from rescued_compare import seq,window
from search import raw
from shortlist import closest
from depth_stress import save
from acquire import D,sha

ROOT=Path('findings/nearby/sff_first')
class Source:
 @staticmethod
 def curves(e):
  if e in cohort.roster():return cohort.sff(cohort.roster()[e])
  if e in controls.roster()and controls.roster()[e].control:return raw(controls.roster()[e])
  raise ValueError('off-roster')
def verify():
 for tag,key in [('receipts.csv',True),('sff_receipts.csv',False)]:
  entries=list(csv.DictReader((cohort.OUT/tag).open()))
  assert len(entries)==len(cohort.roster())
  for x in entries:
   p,q=cohort.get(int(x['epic']),int(x['camp']),key)
   assert all(q[k]==x[k]for k in ('sha256','url','status'))
def run():
 verify();bench=[];ledger=[];trials=[];rows=[];details=[]
 refs=list(csv.DictReader((D/'history.csv').open()))
 for e,r in controls.roster().items():
  if not r.control:continue
  x=run_one(Source,r)
  for v in refs:
   if v['epic']!=str(e)or v['disposition']!='CONFIRMED'or v['default_flag']!='1'or not v['pl_orbper']:continue
   a=[z for z in x['hits']if abs(z['period']/float(v['pl_orbper'])-1.)<.003 and (not v['pl_tranmid']or closest(z,v)[1]<z['duration'])]
   bench.append(dict(epic=e,name=v['pl_name'],ref=v['pl_orbper'],positive=any(u['sign']>0 for u in a),negative=any(u['sign']<0 for u in a)))
 print('Known windows',len(bench),'dimming',sum(r['positive']for r in bench),'brightening',sum(r['negative']for r in bench),flush=True)
 for j,(e,r) in enumerate(cohort.roster().items()):
  x=run_one(Source,r)
  ledger.append(dict(epic=e,nvisits=len(x['visits']),nhits=len(x['hits']),neval=len(x['eval'])))
  if not x['eval']:continue
  if cohort.source(e,r.train[0])[1]['status']=='available':fc=seq(cohort.curves(e))
  else:fc=[]
  sff=seq(Source.curves(e))
  for b in x['eval']:
   v=b['v'];a=quality(x,b);trials.append(a)
   if a['r']>2.85 or a['dr']>1.35 or a['hz']=='edge'or a['score']<2.8:continue
   m,sm=window(sff,v);n,ev=window(fc,v)if fc else ({},[])
   if not m:continue
   key=dict(epic=e,tid=r.tid,p=v['period'],first=v['first'],duration=v['duration'],sign=v['sign'])
   depth=m['depth'];f=.55*min(m['z'],n.get('z',0))+.45*min(m['drop'],n.get('drop',0))
   f-=max(0.,max(m['chi'],n.get('chi',0))**.5-1.6)+.45*(m['n']==2)
   q=dict(**key,rp=a['r'],flux=v['flux'],score=f,z_sff=m['z'],n_sff=m['n'],drop_sff=m['drop'],chi_sff=m['chi'],depth_sff=depth,z_fcor=n.get('z'),n_fcor=n.get('n'),drop_fcor=n.get('drop'),chi_fcor=n.get('chi'),depth_fcor=n.get('depth'))
   rows.append(q)
   if q['score']>4:
    for tag,events in [('K2SFF',sm),('FCOR',ev)]:details.extend(dict(**key,source=tag,**x)for x in events)
 rows.sort(key=lambda r:-r['score'])
 for kind,table in [('controls',bench),('inventory',ledger),('trials',trials),('comparisons',rows),('events',details)]:
  if table:save(ROOT/(kind+'.csv'),table)
 for s in (1,-1):
  q=[a for a in rows if a['sign']==s and a['rp']<2.55 and a['n_sff']>=3]
  print('Sign',s,'trials',len(q))
  for a in q[:6]:print(a['epic'],*[round(a[k],3)for k in ('p','rp','flux','n_sff','z_sff','z_fcor','score')])
if __name__=='__main__':run()
