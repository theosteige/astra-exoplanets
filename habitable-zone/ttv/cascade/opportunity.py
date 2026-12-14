"""No source restoration. Distribution of windows if all native discovery files can be replayed."""
from identity import *
def audit():
 limit()
 local=[I/'calendar.csv.gz',I/'eligibility.csv.gz',I/'intervening.csv.gz',I/'pairs.csv',D.parent/'conservative/pairs.csv']
 prev={v['KIC'] for g in local[-2:]for v in read(g)}
 assert len(prev)==81
 roster=[A/t/'roster.csv.gz'for t in ['kepler','temper']]
 cand=read(local[0]);catalog={v['KIC']:v for v in read(local[1])}
 assert len(cand)==len(catalog)==2167
 proposed=[];excluded=[]
 for row in cand:
  k=row['KIC'];u=catalog[k];why=[]
  if k in prev:why.append('active')
  if u['category']!='blank':why.append('known')
  if float(row['nearest_other_KIC'])<=70.:why.append('unused-owner')
  if min(float(u[k])for k in ['near_prior','near_earlier','near_search'])<=125.:why.append('claimed')
  if float(row['power16'])<.25:why.append('time_or_noise')
  if why:excluded.append(dict(KIC=k,why=' '.join(why)));continue
  proposed.append(row)
 ordered=sorted(proposed,key=lambda r:(-float(r['power16']),-float(r['drift']),-float(r['nearest_other_KIC']),int(r['KIC'])))
 keys={k['KIC']for k in ordered};sources={x['KIC']:x for f in roster for x in read(f)if x['KIC']in keys}
 assert len(keys)==len(sources)==len(ordered)==35
 links=[u for u in read(local[2])if u['primary']in keys and float(u['rho'])<=125.]
 unassigned={x['peer']for x in links};assert not unassigned.intersection(prev|keys)
 pairs=[];expected=set();allpeers=set()
 for rank,r in enumerate(ordered,1):
  k=r['KIC'];m=catalog[k];v=sources[k];neighbors=[w for w in links if w['primary']==k]
  assert v['train']==m['train'] and v['test']==m['test']
  assert not nums(v['train'])&nums(v['test']) and v['nknown']=='0'and v['control']=='False'
  keyset=set()
  for link in neighbors:
   assert float(link['rho'])>70. and float(link['rho'])>float(link['minsep'])
   for tag,j in [('train','D'),('test','H')]:
    weeks=nums(link[j]);assert weeks<=nums(v[tag])
    for q in weeks:
     keyset.add((k,q));keyset.add((link['peer'],q));allpeers.add((link['peer'],q))
  expected.update(keyset)
  pairs.append(dict(**v,tier=r['tier'],survey=r['survey'],static_train=v['train'],static_test=v['test'],skip_D='',skip_H='',intervening=' '.join(b['peer']for b in neighbors),power16=r['power16'],power25=r['power25'],geo=r['score'],nearest_unused=m['nearest_other_KIC'],prior=m['near_prior'],protected=m['near_earlier'],next_owner=m['near_search'],rank=rank,raw_sensitivity=r['expect'],weak_sensitivity=r['drift'],objects_if_eligible=len(keyset)))
 write(D/'pairs.csv',pairs);write(D/'excluded.csv.gz',excluded);write(D/'intervening.csv',links);write(D/'object_scope.csv',[dict(KIC=r['KIC'],control=0)for r in pairs])
 checks={str(p.relative_to(P)):digest(p.read_bytes())for p in local+roster}
 summary=dict(origin=checks,N=len(pairs),roles={name:sum(len(nums(v[name]))for v in pairs)for name in ['train','test']},tiers=Counter(v['tier']for v in pairs),groups=Counter(v['survey']for v in pairs),peers=len(unassigned),adjacencies=len(links),geometric_objects=len(expected),peer_objects=len(allpeers),HTTP_blocks_proxy=9*len(expected),expect=sum(float(k['expect'])for k in ordered),drift=sum(float(k['drift'])for k in ordered))
 save(D/'feasibility.json',summary)
 print({k:v for k,v in summary.items()if k!='origin'},digest((D/'pairs.csv').read_bytes()))
if __name__=='__main__':audit()
