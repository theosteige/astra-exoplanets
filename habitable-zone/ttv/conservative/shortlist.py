"""Frozen static inputs only. Excise every planned quarter common to any owner within 125 arcsec."""
from identity import *
from collections import Counter
A=D.parent.parent/'astra-exoplanets/habitable-zone'
I=D.parent/'innerguard'
def numbers(t):return set(map(int,t.split()))
def show(q):return ' '.join(map(str,sorted(q)))
def run():
 cal=read(I/'calendar.csv.gz');old={r['KIC']for r in read(I/'pairs.csv')}
 selected={r['KIC']:r for r in cal if r['category']=='blank'and float(r['nearest_other_KIC'])>=70. and float(r['power125'])>.08 and int(r['D125'])>=8 and int(r['H125'])>=3 and r['KIC']not in old}
 assert len(selected)==46
 positions={r['KIC']:r for r in read(I/'eligibility.csv.gz')if r['KIC']in selected}
 links=[r for r in read(I/'intervening.csv.gz')if r['primary']in selected and float(r['rho'])<=125]
 write(D/'exclusions.csv',links);write(D/'eligibility.csv',list(positions.values()));write(D/'static_calendar.csv',list(selected.values()))
 p=[A/v/'roster.csv.gz'for v in ['kepler','temper']]
 roster={r['KIC']:r for f in p for r in read(f) if r['KIC']in selected}
 out=[]
 for k,x in selected.items():
  u=positions[k];r=roster[k];e=[j for j in links if j['primary']==k]
  train,test=numbers(r['train']),numbers(r['test'])
  raw={role:set().union(*(numbers(t[role])for t in e))for role in ['D','H']}
  assert raw['D']<=train and raw['H']<=test
  d,h=train-raw['D'],test-raw['H']
  assert not train&test and len(d)==int(x['D125'])and len(h)==int(x['H125'])
  assert min(float(u[t])for t in ('near_prior','near_earlier','near_search'))>125
  assert r['control']=='False'and r['nknown']=='0'
  out.append(dict(**r,tier=x['tier'],survey=x['survey'],static_train=show(d),static_test=show(h),skip_D=show(raw['D']),skip_H=show(raw['H']),intervening=' '.join(j['peer']for j in e),power16=x['power16'],power25=x['power125'],geo=x['score'],nearest_unused=x['nearest_other_KIC'],prior=u['near_prior'],protected=u['near_earlier'],next_owner=u['near_search']))
 write(D/'pairs.csv',out)
 ref=p+[I/k for k in ['calendar.csv.gz','eligibility.csv.gz','intervening.csv.gz','pairs.csv','mask_lock.json']]
 save(D/'provenance.json',{'PROJECT/'+str(z.relative_to(D.parent.parent)):digest(z.read_bytes()) for z in ref})
 print('catalog',len(out),Counter((r['survey'],r['tier'])for r in out))
 for label in ('train','test','static_train','static_test','skip_D','skip_H'):print(label,sum(len(numbers(t[label]))for t in out))
 print('sha256',digest((D/'pairs.csv').read_bytes()))
if __name__=='__main__':run()
