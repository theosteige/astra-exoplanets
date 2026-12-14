"""Check top candidates against other stars at the same cadence and local GLS fits."""
from joint import *
from ensemble import near,table
from rank_k2 import priors,stellar
from collections import defaultdict
def selected(path='tmp/filtered.csv',n=120,focus=()):
 counts={1:0,-1:0};seen=set();pool=defaultdict(list)
 with Path(path).open()as f:
  for r in csv.DictReader(f):
   for key in r:
    if key not in ['stellar','flags','hz','prior']and r[key]!='':r[key]=float(r[key])
   r['epic']=int(r['epic']);r['sign']=int(r['sign'])
   e=r['epic'];sg=r['sign']
   if e in focus and sg!=1:continue
   if focus and e not in focus:continue
   if (e,sg)in seen or counts[sg]>=n:continue
   seen.add((e,sg));counts[sg]+=1;pool[e].append(r)
 return pool
def common(w,v,near=near):
 scores=[]
 for q in w:
  z=near(q.camp,q.c,v['duration'])
  if z is None:scores.append((0.,0.,0.));continue
  a,b,c,d,e,f=z
  scores.append((a,c if v['sign']==1 else d,e if v['sign']==1 else f))
 return np.array(scores)
def check(r,v,windows=windows,common=common):
 w,files=windows(r,v)
 stats1,ev=stats(w,v)
 if not stats1:return dict(status='insufficient',events=ev,trial=v)
 w1,_=windows(r,v,degree=1,bound=2.30)
 w2,_=windows(r,v,degree=2,bound=2.55,use_clean=True)
 stats2,_=stats(w1,v);stats3,_=stats(w2,v)
 a=common(w,v);anomaly=(a[:,1]>.060)|(a[:,2]>.032)
 for z,u in zip(ev,a):
  z.update(ensemble_shift=u[0],ensemble3=u[1],ensemble5=u[2])
 v2=stats([q for q,bad in zip(w,anomaly)if not bad],v)[0]
 rank=.30*min(stats1['z'],v['mes'])+.20*min(stats3.get('z',0.),v['mes'])+.16*min(stats2.get('z',0.),v['mes'])+.16*stats1['drop']+.18*v2.get('z',0.)
 rank-=.88*max(0.,math.sqrt(stats1['chi'])-1.4)+.6*max(0.,stats1['rms']-1.45)
 rank-=.22*max(0.,v['opp']-5.5)+.62*(stats1['n']==2)+.60*(v['dist']<.75)+.85*(stats1['maxshare']>.8)
 rank-=.9*max(0.,-stats1['worst']-1.3)+.45*sum(anomaly)+.9*(len(set(q.camp for q in w))<len(r.train))
 return dict(status='ok',rating=rank,trial=v,events=ev,quadratic=stats1,linear=stats2,clean=stats3,filtered=v2,bad=int(sum(anomaly)))
def main(focus=(),n=100,path='tmp/filtered.csv',run='batch',stars=None,checker=check):
 pool=selected(path,n,focus=focus);s=sample()if stars is None else stars;rows=[]
 root=Path('tmp/vet');root.mkdir(exist_ok=True)
 start=time.monotonic()
 for i,(epic,z)in enumerate(pool.items()):
  for v in z:
   h=sha(json.dumps(v,sort_keys=True).encode())[:14]
   f=root/f'{epic}_{h}.json'
   if f.exists():a=json.loads(f.read_text())
   else:
    a=checker(s[epic],v)
    write(f,json.dumps(a,allow_nan=False).encode())
   if a['status']!='ok':continue
   x=a['quadratic']
   o=dict(epic=epic,sign=v['sign'],p=v['period'],rad=v['estimate_rp'],flux=v['estimate_s'],dr=v['estimate_dr'],nev=x['n'],orig=v['mes'],raw=x['z'],drop=x['drop'],chi=x['chi'],rms=x['rms'],alt=a['linear'].get('z',0.),clean=a['clean'].get('z',0.),veto=a['filtered'].get('z',0.),bad=a['bad'],rate=a['rating'],file=f.name)
   rows.append(o)
   if focus:
    print(' '.join(o.keys()))
    print(*[round(v,3)if isinstance(v,float)else v for v in o.values()])
    for g in a['events']:print(*[round(g[b],4)for b in ['campaign','tc','z','depth','err','peakshare','n','chi','ensemble3','ensemble5']])
  if (i+1)%50==0:print('progress',i+1,'of',len(pool),round(time.monotonic()-start,1),flush=True)
 if not rows:return
 rows.sort(key=lambda z:-z['rate'])
 with Path(f'tmp/{run}.csv').open('w')as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
 if not focus:
  print(' '.join(rows[0].keys()))
  for sg in [1,-1]:
   for o in [i for i in rows if i['sign']==sg][:12 if sg==1 else 4]:print(*[round(v,3)if isinstance(v,float)else v for v in o.values()])
if __name__=='__main__':
 if sys.argv[1]=='focus':main(tuple(map(int,sys.argv[2:])),run='focus')
 else:main(n=int(sys.argv[1]),path=sys.argv[2],run=sys.argv[3])
