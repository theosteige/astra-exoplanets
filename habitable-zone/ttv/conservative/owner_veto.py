"""Propagate proper motions, guard all omitted or uncertain owners at every Kepler date."""
from identity import *
from collections import defaultdict
def qset(s):return set(map(int,s.split()))
def quarters(s):return set(i+1 for i,t in enumerate(s)if t=='1')
def text(s):return ' '.join(map(str,sorted(s)))
def exact():
 xs=read(D/'eligibility.csv');src={r['KIC']:r for r in read(D/'pairs.csv')};f=read(D/'field.csv')
 before={r['KIC']:r for r in read(D/'screen.csv')};registry=defaultdict(list)
 for r in f:
  if r['KIC']and r['KIC']!=r['host']:registry[r['host'],r['KIC']].append(r)
 table=[];alloc=[]
 for r in xs:
  k=r['KIC'];b=src[k];s=before[k];tags=s['preflight'].split();origD=qset(r['train']);origH=qset(r['test'])
  assert origD==qset(b['train'])and origH==qset(b['test'])and not origD&origH
  drop=qset(b['skip_D'])|qset(b['skip_H']);nom=set()
  md=2.e5
  for j,dist,kp,marks,ex in json.loads(r['neighbors']):
   alive=quarters(marks)&(origD|origH)
   if not alive:continue
   nom.add(str(j))
   same=registry[k,str(j)]
   reliable=len(same)==1 and same[0]['nmatch']=='1' and same[0]['pmra']and same[0]['pmdec']and float(same[0]['ks_sep'])<=1.
   sep0=float(same[0]['sep_min'])if reliable else None
   # Include the motion and the local coordinate error. An unmatched owner inside
   # 145 arcsec is excluded in every common quarter even if its quoted center lies farther away.
   lo=min(float(dist),sep0-1.)if reliable else float(dist)-20.
   exclude=(lo<=125.)
   if exclude:drop.update(alive)
   else:md=min(md,lo)
   table.append(dict(KIC=k,peer=j,astrometry=int(bool(reliable)),metadata_arcsec=dist,propagated=sep0,lower_bound=lo,marks=marks,coobserved=text(alive),exclude=int(exclude),source_ids=' '.join(x['GaiaDR3']for x in same)))
  for (host,j),q in registry.items():
   if host!=k or j in nom:continue
   for a in q:
    alive=quarters(a['quarters'])&(origD|origH)
    if alive and float(a['sep_min'])<=126.:
     if 'unassociated-owner' not in tags:tags.append('unassociated-owner')
     drop|=alive
  d=origD-drop;h=origH-drop
  if len(d)<8 or len(h)<3:tags.append('coverage')
  assert d<=qset(b['static_train'])and h<=qset(b['static_test'])
  assert all(not (qset(t['coobserved'])&(d|h))for t in table if t['KIC']==k and int(t['exclude']))
  alloc.append(dict(s,train=text(d),test=text(h),skipD=text(origD-d),skipH=text(origH-h),preflight=' '.join(tags),ranked=int(not tags),closest_active=md))
 write(D/'owner_veto.csv',table)
 alloc.sort(key=lambda r:-float(r['score']))
 write(D/'eligible.csv',alloc)
 live=[x for x in alloc if x['ranked']]
 print('cleared',len(live),'D',sum(len(qset(x['train']))for x in live),'H',sum(len(qset(x['test']))for x in live))
 print('ids',' '.join(x['KIC']for x in live))
 print('minimum',min((x['closest_active']for x in live),default=None))
if __name__=='__main__':exact()

