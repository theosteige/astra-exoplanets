"""Post-test clock contamination audit over all non-control trial visits."""
import json,csv,math,collections
from pathlib import Path
def rows(p):
 with open(p,newline='')as f:return list(csv.DictReader(f))
def run():
 reference=collections.defaultdict(list)
 for r in rows('reference_periods.csv'):
  if r['e'] and r['p']:reference[r['tic']].append((float(r['p']),float(r['e']),r['ref']))
 fits=rows('native.csv');out=[]
 for trial in rows('heldout/tests_scored.csv'):
  if trial['type']=='control':continue
  a=fits[int(trial['clock'].split('_')[-1])]
  assert a['tic']==trial['tic']
  obs=json.loads(trial['t_details']or '[]');early=json.loads(a['details']);p=float(trial['p'])
  width=.6*float(trial['hours'])/24.
  results=[]
  for known,epoch,source in reference[trial['tic']]:
   if not 0.1<known<p*.995 or not -60000.<epoch<10000.:continue
   cuts=[abs(math.remainder(x['btjd']-epoch,known))<width for x in early+obs]
   n=sum(cuts[:len(early)]);m=sum(cuts[len(early):])
   results.append((n+m,m,n,source,known,epoch))
  if not results:continue
  total,m,n,src,known,e=max(results)
  out.append(dict(clock=trial['clock'],tic=trial['tic'],test_gain=trial['t_dln_fixed'],period=p,reference=src,known_period=known,known_epoch_btjd=e,all_central_hits=total,discovery_hits=n,discovery_n=len(early),test_hits=m,test_n=len(obs)))
 with open('short_overlaps.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
 for r in out:
  if r['all_central_hits']>=2 or (r['test_hits']>0 and float(r['test_gain'])>0):print(r['clock'],round(r['period'],4),r['known_period'],r['discovery_hits'],r['test_hits'],r['test_gain'][:7],flush=True)
if __name__=='__main__':run()
