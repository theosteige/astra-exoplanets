"""Preliminary guard only. Preserve nominal roles and permanently suppress any quarter
co-observed with an otherwise unused KIC at <=55 arcsec. No measurements or headers."""
from inventory import *
def prepare():
 scans={v['KIC']:v for v in read(D/'calendar.csv.gz') if float(v['nearest_other_KIC'])>=70. and v['tier']in ('late','early')and v['category']=='blank'and float(v['power55'])>.08 and float(v['power16'])>.08}
 orig={v['KIC']:v for v in read(A/'kepler/roster.csv.gz')if v['KIC']in scans};assert set(orig)==set(scans)
 positions={v['KIC']:v for v in read(D/'eligibility.csv.gz')if v['KIC']in scans}
 links=collections.defaultdict(list)
 for row in read(D/'intervening.csv.gz'):
  if row['primary']in scans and float(row['rho'])<=55.:links[row['primary']].append(row)
 def parse(s):return set(map(int,s.split()))
 def group(s):return ' '.join(map(str,sorted(s)))
 trial=[]
 for k,r in scans.items():
  info=orig[k];x=positions[k]
  m={z:set().union(*(parse(t[z])for t in links[k])) for z in ['D','H']}
  t,h=(parse(info[z])for z in ('train','test'))
  assert m['D']<=t and m['H']<=h and not(t&h)
  assert len(t-m['D'])==int(r['D55'])and len(h-m['H'])==int(r['H55'])
  trial.append(dict(**info,tier=r['tier'],static_train=group(t-m['D']),static_test=group(h-m['H']),skip_D=group(m['D']),skip_H=group(m['H']),intervening=' '.join(v['peer']for v in links[k]),power16=r['power16'],power25=r['power55'],geo=r['score'],nearest_unused=r['nearest_other_KIC'],prior=x['near_prior'],protected=x['near_earlier'],next_owner=x['near_search']))
 save('pairs.csv',trial)
 print('Static',len(trial),'partial overlap',sum(bool(t['intervening'])for t in trial),'D,H,excluded',*[sum(len(t[c].split())for t in trial) for c in ['static_train','static_test','skip_D','skip_H']])
 print('closest old',min(min(float(t[x])for x in ('prior','protected','next_owner'))for t in trial))
if __name__=='__main__':prepare()
