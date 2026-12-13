"""Aggregate registered outcomes from the three compact evidence packages without opening flux arrays."""
from pathlib import Path
import csv,collections,json,gzip,hashlib,sys
def get(f):
 with open(f,newline='')as h:return list(csv.DictReader(h))
def main():
 included=[];counts={};measurements=set()
 def record(group,kind,identifier,c,hit,gain):
  counts.setdefault((group,kind),collections.Counter())
  q=counts[group,kind];q.update(dict(registered=1,covered=int(c>0),positive_gain=int(gain>0.),passed=int(hit)))
  included.append((group,kind,identifier))
 for group,path in [('initial','heldout/tests_scored.csv'),('dense','deeper/heldout/tests_scored.csv'),('bright_hosts','late/heldout/tests_scored.csv')]:
  for r in get(path):record(group,r['type'],r['clock'],int(r['test_n']),r['screen_hit']=='True',float(r['t_dln_fixed']or'0'))
 c={r['clock']:r['type']for r in get('speculoos/clocks.csv')}
 for r in get('speculoos/s75.csv'):record('SPECULOOS-3',c[r['clock']],r['clock'],int(r['t_nvis']),r['repeated']=='True',float(r['t_dln_fixed']or'0'))
 for p in ['exposures.csv.gz','deeper/exposure_index.csv.gz','late/exposure_index.csv.gz']:
  with gzip.open(p,'rt')as h:
   for r in csv.DictReader(h):
    if r.get('directory')!='heldout'and r.get('role')!='test':continue
    k=(r['tic'],r['sector']);assert k not in measurements
    measurements.add(k)
 total=[]
 for key,v in sorted(counts.items()):
  total.append(dict(survey=key[0],kind=key[1],**v))
 for kind in sorted(set(k[1]for k in counts)):
  a=collections.Counter(registered=0,covered=0,positive_gain=0,passed=0)
  for (g,s),v in counts.items():
   if s==kind:a.update(v)
  total.append(dict(survey='all',kind=kind,**a))
 print('registered trial clocks',len(included),'disjoint target-sector visits',len(measurements))
 writer=csv.DictWriter(sys.stdout,fieldnames=list(total[0]),lineterminator='\n');writer.writeheader();writer.writerows(total)
if __name__=='__main__':main()
