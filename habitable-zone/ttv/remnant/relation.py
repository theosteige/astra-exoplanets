"""Summarize role alignment of distinct previous Kepler peers. No data or release."""
from inventory import *
def run():
 old=[dict(z,survey=n)for n in ('kepler','temper')for z in read(P/n/'roster.csv.gz')]
 x=sky(old)
 ids={v['KIC']:v for v in read(D/'identity.csv')};f={v['GaiaDR3']:v for v in read(D/'field_guard.csv')}
 g=[v for v in read(D/'neighbor_shield.csv')if v['conflict']=='1']
 assert all(v['next_kepler']==v['adjacent']or abs(float(v['next_kepler'])-float(v['adjacent']))<.001 for v in g)
 rows=[]
 nums=lambda s:set(map(int,s.split()))
 fmt=lambda a:' '.join(map(str,sorted(a)))
 ag=collections.defaultdict(list)
 for v in g:
  j=f[v['gaia']];k=j['host'];target=ids[k]
  b=separation(j,x);d0=separation(target,x)
  for i in np.flatnonzero(b<130.):
   peer=old[i]
   if peer["KIC"]==k:continue
   a=nums(peer['train'])&nums(target['test']);b0=nums(peer['test'])&nums(target['train'])
   assert target['KIC']!=peer['KIC']and peer['KIC']not in ids
   rows.append(dict(KIC=k,gaia=j['GaiaDR3'],G=j['G'],field_KIC=j['KIC'],field_offset=j['sep_min'],guard_min=v['next_kepler'],peer=peer['KIC'],peer_to_field0=b[i],peer_to_target0=d0[i],survey=peer['survey'],HcrossD=fmt(a),DcrossH=fmt(b0),D=target['train'],H=target['test'],peerD=peer['train'],peerH=peer['test']))
   ag[k].append((peer['KIC'],j['GaiaDR3'],a,b0))
 assert len(rows)>=len(g)
 output('adjacent.csv',rows)
 for k,items in ag.items():
  hs=set.union(*(v[2]for v in items));ds=set.union(*(v[3]for v in items))
  print(k,sorted(set(v[0]for v in items)),len(items),'would lose',len(ds),'D',len(hs),'H',sorted(hs),'retain at most',sorted(nums(ids[k]['test'])-hs))
if __name__=='__main__':run()
