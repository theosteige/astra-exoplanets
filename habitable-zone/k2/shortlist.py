"""Compact triage of the signed discovery peaks. No holdout files are used."""
from acquire import *
import math
R=Path('tmp/results');OUT=Path('findings')
def load(r):
 p=R/f'{r.epic}.json.gz'
 if p.exists():return json.loads(gzip.decompress(p.read_bytes()))
def closest(v,x):
 p=float(x['pl_orbper'] or 0.);epoch=float(x['pl_tranmid'] or 0.)
 if p<=0:return 1.,1.
 if epoch>2e6:epoch-=2454833
 return abs(v['period']/p-1),abs(math.remainder(v['epoch']-epoch,p))
def known():
 d={}
 for x in csv.DictReader((D/'history.csv').open()):
  if x['pl_orbper']:d.setdefault(int(x['epic']),[]).append(x)
 return d
def summarize(n=16):
 rows=[];ctrl=[];visits=0;k=known();nr=0
 for i,r in enumerate(sample().values()):
  data=load(r)
  if data is None:continue
  nr+=1
  visits+=len(data['visits'])
  hits=data['hits']
  if r.control:
   for x in k.get(r.epic,[]):
    if x['default_flag']!='1' or x['disposition']!='CONFIRMED':continue
    p=float(x['pl_orbper']);z=[v for v in hits if v['sign']==1 and closest(v,x)[0]<.003 and (closest(v,x)[1]<v['duration']or not x['pl_tranmid'])]
    best=max(z,key=lambda v:v['rank_score'],default={})
    ctrl.append(dict(epic=r.epic,name=x['pl_name'],ref=p,found=len(z)>0,**best))
   continue
  rot=[u for m in data['visits'] for u in m['rot']]
  for v in hits:
   opp=max([u['rank_score'] for u in hits if u['sign']!=v['sign']and (u['nev']>2)==(v['nev']>2)]+[0.])
   periodic=min([abs(math.remainder(v['period']/p,1))/(v['duration']/p)for p,a in rot if a>.35]+[99.])
   a=[x['pl_name']for x in k.get(r.epic,[]) if closest(v,x)[0]<.003]
   score=v['rank_score']-.40*max(0,opp-5.3)-.28*max(0,v['rms']-1.45)-.5*(v['nev']==2)-1.4*(periodic<1.)-1.2*bool(a)
   if len(data['visits'])>1 and v['nc']<2:score-=1.
   rows.append(dict(i=i,epic=r.epic,tid=r.tid,test=r.test[0] if r.test else '',r=r.r,mag=r.mag,prior=r.known,dist=periodic,opp=opp,score=score,prv=r.prv,pem=r.pem,matched=' '.join(sorted(set(a))),**v))
 print('searched',nr,'campaigns',visits,'peaks',len(rows),'controls',sum(x['found'] for x in ctrl),len(ctrl))
 def export(p,t,cols):
  if not t:return
  with p.open('w')as f:
   w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(t)
 cols='epic name ref found'.split()+sorted({j for q in ctrl for j in q} - {'epic','name','ref','found'})
 export(OUT/'positive.csv',ctrl,cols)
 if not rows:return
 rows.sort(key=lambda v:-v['score'])
 export(Path('tmp/peaks.csv'),rows,list(rows[0]))
 obj=[]
 fields='epic tid prior sign period nev mes drop chi parity opp nc dratio rp flux dist score'.split()
 print(' '.join(fields))
 for sg in [1,-1]:
  uniq=set()
  for v in rows:
   if v['sign']!=sg or v['epic']in uniq or v['matched']or not (.4<v['dratio']<=1.38 and .2<v['rp']<2.8 and v['prv']*.80<v['period']<v['pem']*1.18):continue
   if len(uniq)<n:print(*[(round(v[c],3)if isinstance(v[c],float)else v[c]) for c in fields])
   obj.append(v);uniq.add(v['epic'])
 export(Path('tmp/best.csv'),obj,list(rows[0]))
if __name__=='__main__':summarize(*(map(int,sys.argv[1:])))
