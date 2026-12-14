"""Single-campaign, sign-symmetric scan on archived K2 discovery times only."""
from acquire_ext import ext_sample,obtain,LOCKS
from input_manifest import omitted
from search import *
from clean_search import clean
from ensemble import build_map
from collections import Counter,defaultdict
from joint import shape,win
import math,copy,re
from functools import partial
import vet,rank_k2

@lru_cache()
def unavailable(stage):return omitted(stage)
def train(stage,r):
 if (r.epic,r.train[0])in unavailable(stage):return None
 b,q=obtain(stage,r.epic)
 # Several K2SFF flux columns use FORTRAN asterisks for overflows.
 # Preserve the archived bytes and drop only those explicitly invalid cadences.
 if b'*' in b:
  b,count=re.subn(rb'(?m),[ ]*[*]{3,},[ ]*$',b', nan,',b)
  print('K2SFF overflow placeholders',stage,r.epic,count,flush=True)
 a=series(b)
 if a is None:return None
 t,y=a
 if r.kind=='blocked' and ((t>=q['first']+28)&(t<q['first']+47)).any():raise RuntimeError('mask')
 return t,y,q
def build(stage,camp,maximum=380):
 out=Path('tmp')/stage/'ensembles'
 chosen=sorted((r for r in ext_sample(stage).values()if r.train==(camp,)and r.known=='False'),key=lambda r:sha(str(r.epic).encode()))[:maximum]
 if len(chosen)<30:return
 data=[]
 for r in chosen:
  a=train(stage,r)
  if a is None:continue
  t,y,q=a
  if len(t)>550:data.append((r.epic,t,y,q['sha256']))
 if len(data)<25:return
 mid=np.median([.5*(t[0]+t[-1])for _,t,_,_ in data])
 ref=data[0][1];anchor=ref[0]+CAD*int(round((mid-ref[0])/CAD))
 build_map(camp,data,out,len(chosen),anchor)
@lru_cache()
def table(stage,camp):
 p=Path('tmp')/stage/'ensembles'/f'c{camp}.csv'
 if p.exists():return np.loadtxt(p,skiprows=1,delimiter=',')
def near(stage,camp,t,width):
 a=table(stage,camp)
 if a is None:return None
 b=a[abs(a[:,0]-t)<max(.75*CAD,.5*(CAD+width))]
 if not len(b):return None
 return np.max([abs(b[:,2]),b[:,3],b[:,4],b[:,5],b[:,6],b[:,7]],axis=1)
@lru_cache()
def prior(stage):
 z=defaultdict(list)
 for rec in csv.DictReader((D/stage/'history.csv').open()):
  if rec['pl_orbper']:z[int(rec['epic'])].append(rec)
 return z
def mask(stage,r,t,y):
 if r.known!='True':return t,y
 keep=np.ones_like(t,dtype=bool)
 for a in prior(stage)[r.epic]:
  if not a['pl_tranmid']:continue
  p=float(a['pl_orbper']);e=float(a['pl_tranmid'])
  if e>2e6:e-=2454833.
  if p<=0 or abs(e)>50000:continue
  h=float(a['pl_trandur']or 0.)
  if h<.2 or h>14:h=np.clip(.7*r.dur_h*(p/r.prg)**(1/3),.8,5.)
  keep&=abs(phase(t,p,e))>min(.19*p,1.07*h/24+.009)
 return t[keep],y[keep]
def process(stage,r,control=False,mirror=1.,inject=None):
 a=train(stage,r);c=r.train[0]
 if a is None:return
 t,y,q=a
 if not control:t,y=mask(stage,r,t,y)
 if inject is not None:
  p,e,d,depth=inject
  y=y-depth*shape(phase(t,p,e),d,.13)
 t,y,n=clean(r,c,t,y*mirror,table=partial(table,stage))
 if len(t)<250:return
 v=prep(t,y)
 if v is None:return
 meta=dict(sha256=q['sha256'],camp=c,n=len(t),removed=n,rot=v[3],sig=v[2])
 s=copy.copy(r)
 if control:s.control='known'
 return dict(epic=s.epic,control=s.control,visits=[meta],hits=scan([(c,v)],s,ns=42,top=12))
def run(stage,lo=0,hi=100000,control=0):
 start=time.monotonic();stars=ext_sample(stage);cnt=Counter()
 folder=Path('tmp')/stage/('controls'if control else 'results')
 folder.mkdir(exist_ok=True,parents=True);code()
 for i,r in enumerate(list(stars.values())[lo:hi],lo):
  if control and r.known!='True':continue
  p=folder/f'{r.epic}.json.gz'
  if p.exists():cnt['cached']+=1;continue
  try:
   v=process(stage,r,bool(control))
   if v is None:cnt['sparse']+=1;continue
   write(p,gzip.compress(json.dumps(v,separators=(',',':')).encode(),compresslevel=3,mtime=0))
   cnt['processed']+=1
  except Exception as er:print('failure',r.epic,repr(er),flush=True);cnt['error']+=1
  if (i+1)%100==0 or i<3:print(stamp(),i+1,round(time.monotonic()-start,1),dict(cnt),flush=True)
 print(stamp(),'end',dict(cnt),flush=True)
def rank(stage):
 rows=[];n=0;folder=Path('tmp')/stage
 for e,r in ext_sample(stage).items():
  f=folder/'results'/f'{e}.json.gz'
  if not f.exists():continue
  n+=1;x=json.loads(gzip.decompress(f.read_bytes()))
  z=copy.copy(r)
  z.test=({'blocked':-1,'external':0,'paired11':111}[r.kind],)
  param=dict(TWOMASS=r.tm_name,contratio=r.blend or 0,disposition='',duplicate_id='',lumclass='DWARF',Teff=r.t,rad=r.r,mass=r.mass,lum=r.lum)
  for v in rank_k2.rows(z,x,param,prior(stage).get(e,[])):
   v['stellar']=r.origin;v['flags']=r.flags
   if v['score']>=4.6 and v['drop']>2.55:rows.append(v)
 print(stamp(),n,'science stars',len(rows),'retained',Counter(x['sign']for x in rows))
 if not rows:return
 rows.sort(key=lambda v:-v['score'])
 with (folder/'rank.csv').open('w')as f:
  w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
def windows(stage,r,v,degree=2,bound=2.85,use_clean=False):
 p,e,d=v['period'],v['first'],v['duration']
 n=int(round((v['last']-e)/p));out=[]
 t,y,q=train(stage,r);t,y=mask(stage,r,t,y)
 if len(y)<200:return [],[]
 v=prep(t,y)
 if not v:return [],[]
 sig=v[2]
 if use_clean:y=v[1]
 for j in range(math.ceil((t[0]-e-.5*d)/p),math.floor((t[-1]-e+.5*d)/p)+1):
  c=e+j*p
  a=win(t,y,sig,c,d,degree,bound)
  if a:
   a.camp=r.train[0];a.j=j;a.frac=j/max(n,1);out.append(a)
 return out,[q]
def vet_stage(stage,n=300):
 checker=partial(vet.check,windows=partial(windows,stage),common=partial(vet.common,near=partial(near,stage)))
 vet.main(n=n,path=f'tmp/{stage}/rank.csv',run=f'{stage}/vet',stars=ext_sample(stage),checker=checker)
if __name__=='__main__':
 stage,action=sys.argv[1:3];arg=list(map(int,sys.argv[3:]))
 if action=='maps':
  for c in arg or sorted(set(r.train[0]for r in ext_sample(stage).values())):build(stage,c)
 elif action=='scan':run(stage,*arg)
 elif action=='rank':rank(stage)
 elif action=='vet':vet_stage(stage,*arg)
 else:raise ValueError(action)
