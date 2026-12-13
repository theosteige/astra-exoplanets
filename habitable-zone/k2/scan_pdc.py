"""Independent detection pipeline on the same photons as the K2SFF discovery split.

Compare candidate clocks on both reductions, preserving the correlation by ranking
the weaker reduction instead of multiplying their likelihoods. No test data.
"""
from clean_search import *
from pdc import pdc_sample,products
from ensemble import build_map
from joint import win,stats
from rank_k2 import rows,known
from collections import Counter
ROOT=Path('tmp/pdc')
def make_maps():
 by_camp=Counter(c for r in pdc_sample().values() if not r.control for c in r.train)
 for c,n in by_camp.items():
  if n<35:continue
  cohort=sorted([r for r in pdc_sample().values()if c in r.train and not r.control],
               key=lambda x:sha(str(x.epic).encode()))[:400]
  a=[]
  for r in cohort:
   for cc,t,y,q in products(r):
    if cc==c:a.append((r.epic,t,y,q['sha256']))
  build_map(c,a,ROOT/'ensemble',n)
@lru_cache()
def pdctable(c):
 p=ROOT/'ensemble'/f'c{c}.csv'
 if p.exists():return np.loadtxt(p,delimiter=',',skiprows=1)
def pdc_scan(r,st,mirror=1.):
 q,pri=update(r,st)
 if q is None:return None
 a=[];metadata=[]
 for c,t,y,h in products(r):
  t,y=masked(r,t,y)
  t,y,dropped=clean(r,c,t,y*mirror,table=pdctable)
  if len(t)<250:continue
  v=prep(t,y)
  if not v:continue
  a.append((c,v));metadata.append(dict(camp=c,n=len(t),sig=v[2],rot=v[3],removed=dropped,sha256=h['sha256']))
 return dict(epic=r.epic,control=r.control,visits=metadata,stellar=pri,hits=scan(a,q,ns=44,top=12))
def run(lo=0,hi=2000):
 st=stellar();cnt=Counter();folder=ROOT/'results';folder.mkdir(exist_ok=True,parents=True)
 t=time.monotonic()
 for i,r in enumerate(list(pdc_sample().values())[lo:hi],lo):
  out=folder/f'{r.epic}.json.gz'
  if out.exists():cnt['cached']+=1;continue
  data=pdc_scan(r,st)
  if not data:cnt['stellar']+=1;continue
  write(out,gzip.compress(json.dumps(data,separators=(',',':')).encode(),compresslevel=3,mtime=0));cnt['processed']+=1
  if i<3 or (i+1)%30==0:print(stamp(),i+1,round(time.monotonic()-t,2),dict(cnt),flush=True)
 print('done',dict(cnt),flush=True)

def reduce_data(r,source):
 result=[]
 for c,t,y,q in source:
  t,y=masked(r,t,y)
  if len(t)<250:continue
  v=prep(t,y)
  if not v:continue
  result.append((c,t,y,v[2]))
 return result
def measure(data,v,degree=2,bound=2.85):
 w=[];p,e,d=v['period'],v['first'],v['duration']
 n=max(1,round((v['last']-e)/p))
 for c,t,y,sig in data:
  lo=math.ceil((t[0]-e-.5*d)/p);hi=math.floor((t[-1]-e+.5*d)/p)
  for j in range(lo,hi+1):
   mid=e+j*p
   left,right=np.searchsorted(t,[mid-max(.16,d*bound),mid+max(.16,d*bound)])
   if right-left<8:continue
   l=win(t,y,sig,mid,d,degree,bound)
   if l:l.camp=c;l.j=j;l.frac=j/n;w.append(l)
 return stats(w,v)

def trials(r,st,prior,n=2):
 seen=[]
 for source,folder in [('pdc',ROOT/'results'),('clean',Path('tmp/clean')),('sff',Path('tmp/results'))]:
  f=folder/f'{r.epic}.json.gz'
  if not f.is_file():continue
  x=json.loads(gzip.decompress(f.read_bytes()))
  hits=rows(r,x,st.get(r.epic),prior.get(r.epic,[]))
  taken=Counter()
  for v in sorted(hits,key=lambda v:-v['score']):
   p,e,d,sg=v['period'],v['first'],v['duration'],v['sign']
   key=(sg,v['nev']==2)
   if v['hz']=='margin' or v['estimate_rp']>2.65 or v['estimate_dr']<.39 or v['estimate_dr']>1.39:continue
   if v['mes']<5.0 or v['drop']<2.95:continue
   if taken[key]>=n:continue
   if any(abs(p-a['period'])<.03*d and abs(e-a['first'])<.26*d and sg==a['sign']for a in seen):continue
   taken[key]+=1;seen.append(v);yield source,v

def quality(q,ev,n_visits):
 if q['n']<2:return -99.
 score=.64*min(q['z'],25.)+.36*min(q['drop'],25.)
 score-=1.05*max(0.,math.sqrt(q['chi'])-1.35)+.64*max(0.,q['rms']-1.5)
 score-=1.1*max(0.,-q['worst']-.6)+.75*(q['n']==2)+.7*(q['maxshare']>.74)
 score-=.9*(len(set(x['campaign']for x in ev if x['z']>1.5))<n_visits)
 return score

def consensus(r,st,prior,n=2):
 options=list(trials(r,st,prior,n=n))
 if not options:return []
 series=[reduce_data(r,z)for z in [raw(r),products(r),products(r,-1)]]
 entries=[]
 for origin,v in options:
  fits=[];scores=[]
  for data in series:
   q,ev=measure(data,v)
   if not q:break
   fits.append((q,ev));scores.append(quality(q,ev,len(r.train)))
  if len(fits)<2:continue
  s,p=fits[:2];q0,q1=s[0],p[0]
  r0={z['cycle']:z for z in s[1]};r1={z['cycle']:z for z in p[1]}
  same=set(r0)&set(r1)
  agreement=[min(r0[j]['z'],r1[j]['z'])for j in same]
  agreeing=sum(a>1.65 for a in agreement)
  dis=max([abs(r0[j]['depth']-r1[j]['depth'])/math.hypot(r0[j]['err'],r1[j]['err'])for j in same]+[0.])
  minscore=min(scores[:2]);base=.88*minscore+.12*max(scores[:2])
  if len(scores)>2:base-=.20*max(0.,minscore-scores[2]-1.5)
  base-=.30*max(0.,dis-3.)+.65*max(0.,3-agreeing)+.25*max(0.,v['opp']-7.)+.6*(v['dist']<.75)
  if base<2.95:continue
  root=ROOT/'trials';root.mkdir(exist_ok=True,parents=True)
  out=dict(trial=v,source=origin,fits=fits,scores=scores,score=base,agreeing=agreeing,dis=dis)
  h=sha(json.dumps(v,sort_keys=True).encode())[:14]
  f=root/f'{r.epic}_{origin}_{h}.json'
  write(f,json.dumps(out,allow_nan=False).encode())
  entries.append(dict(epic=r.epic,sign=v['sign'],p=v['period'],rad=v['estimate_rp'],flux=v['estimate_s'],dr=v['estimate_dr'],n0=q0['n'],n1=q1['n'],agree=agreeing,dis=dis,z0=q0['z'],z1=q1['z'],drop0=q0['drop'],drop1=q1['drop'],score=base,source=origin,file=f.name))
 return entries
def compare(n=2):
 st=stellar();prior=known();a=[];t=time.monotonic()
 for i,r in enumerate(pdc_sample().values()):
  if r.control:continue
  a.extend(consensus(r,st,prior,n=n))
  if (i+1)%40==0:print(stamp(),i+1,len(a),round(time.monotonic()-t,2),flush=True)
 if not a:return
 a.sort(key=lambda v:-v['score'])
 with (ROOT/'joint.csv').open('w')as f:
  w=csv.DictWriter(f,list(a[0]),lineterminator='\n');w.writeheader();w.writerows(a)
 for sg in [1,-1]:
  seen=set()
  for v in a:
   if v['sign']!=sg or v['epic']in seen:continue
   seen.add(v['epic'])
   print(*[round(x,3)if isinstance(x,float)else x for x in v.values()])
   if len(seen)>=12:break
if __name__=='__main__':
 if sys.argv[1]=='maps':make_maps()
 elif sys.argv[1]=='scan':run(*map(int,sys.argv[2:]))
 elif sys.argv[1]=='compare':compare(*map(int,sys.argv[2:]))
 else:raise ValueError(sys.argv[1])
