"""Discovery-only signed searches on the EVEREST and late-K pilots.

Time series in the two discovery stages follow separately frozen sample files.
No TESS measurements and no reserved campaigns are touched here.
"""
from search import *
from rank_k2 import bounds
from collections import Counter,defaultdict
from depth_stress import save
from shortlist import closest
from c5_sensitivity import event_windows,stat2
from scipy.ndimage import median_filter
import math

def getstage(stage):
 if stage=='everest':
  import everest_fetch as src
  return src,'everest_light'
 if stage=='latek':
  import latek_fetch as src
  return src,'latek'
 raise ValueError(stage)
def freeze(r):
 return dict(epic=r.epic,tid=r.tid,train=r.train,test=r.test,r=r.r,mass=r.mass,t=r.t,lum=r.lum,mag=r.mag)
def base(t,y):
 # A broad robust median handles slow variation. Exposure spacing in K2 is
 # nearly regular except for gaps. The detection statistic projects out local
 # curvature at every duration, independently for each campaign.
 y=y-np.median(y);window=65
 med=median_filter(y,size=window,mode='nearest')
 a=prep(t,y-med)
 if not a:return
 t0,z,sig,rot=a
 # Suppress isolated one-cadence impulses with local contrast of either sign.
 spike=abs(z[1:-1]-.5*(z[:-2]+z[2:]))>6.5*sig
 close=abs(z[:-2]-z[2:])<2.5*sig
 links=(t0[2:]-t0[:-2])<2.5*CAD
 bad=np.r_[False,spike&close&links,False]
 if bad.sum():t0=t0[~bad];z=z[~bad]
 return t0,z,sig,rot
def run_one(src,r):
 visits=[];obs=[];segs=[]
 for c,t,y,m in src.curves(r.epic):
  if len(t)<220:continue
  s=base(t,y)
  if not s:continue
  sig=max(8.,mad(np.diff(y)[np.diff(t)<1.45*CAD])/math.sqrt(2))
  obs.append((c,t,y,sig));segs.append((c,s))
  visits.append(dict(campaign=c,origin=m['sha256'],n=len(t),used=len(s[0]),sigma=sig,rot=s[-1]))
 hits=scan(segs,r,ns=60,top=10)
 if r.control:return dict(star=freeze(r),visits=visits,hits=hits,eval=[])
 tests=[];n=Counter()
 for v in sorted(hits,key=lambda q:-q['rank_score']):
  sign=v['sign'];key=(sign,v['nev']==2)
  if n[key]>=4 or v['mes']<4.95 or v['drop']<2.8 or v['n2']<2 or v['nc']<len(r.train):continue
  rv,rg,mg,em=bounds(r.t)
  if not .20<v['rp']<2.82 or not em*.90<v['flux']<rv*1.12 or not .40<v['dratio']<1.40:continue
  if any(abs(a['v']['first']-v['first'])<.35*v['duration'] and abs(a['v']['last']-v['last'])<.35*v['duration'] and a['v']['sign']==sign for a in tests):continue
  fit=[]
  for degree,bound,preserve in [(1,4.,False),(2,2.85,True),(2,5.,False)]:
   w=event_windows(obs,v,degree=degree,bound=bound,preserve=preserve)
   m,ev=stat2(w,v)
   if not m:break
   fit.append((m,ev))
  if len(fit)<3:continue
  n[key]+=1;tests.append(dict(v=v,fit=fit))
 return dict(star=freeze(r),visits=visits,hits=hits,eval=tests)
def path(stage,e):return Path('tmp',stage,'rescue',f'{e}.json.gz')
def run(stage,hi=2000):
 src,folder=getstage(stage)
 n=Counter();t0=time.monotonic()
 for i,r in enumerate(list(src.roster().values())[:hi]):
  p=path(stage,r.epic)
  if p.exists():n['cache']+=1;continue
  if any(not(A/folder/f'{r.epic}_{c}.json').exists()for c in r.train):n['missing']+=1;continue
  x=run_one(src,r)
  write(p,gzip.compress(json.dumps(x,allow_nan=False,separators=(',',':')).encode(),compresslevel=2,mtime=0));n['done']+=1
  if n['done']<=2 or n['done']%40==0:print(stage,i,n,round(time.monotonic()-t0,2),'s',flush=True)
 print(stage,'complete',n,round(time.monotonic()-t0,2),'s',flush=True)
def quality(x,q):
 v=q['v'];fits=q['fit'];star=x['star'];sg=v['sign']
 def med(k):return float(np.median([r[k]for r,ev in fits]))
 allz=[r['z']for r,ev in fits]
 m,ev=fits[0]
 spikes=[a['adjacent_plus']if sg>0 else a['adjacent_minus']for a in ev]
 count=sum(h>4.5 for h in spikes);frac=count/len(spikes)
 concurrence=min(len({a['campaign']for a in ee if a['z']>1.5})for k,ee in fits)
 dstar=star['r']*109.076*math.sqrt(max(0.,med('depth'))*1e-6)
 p=v['period'];t=v['duration'];rot=[(u,w)for visit in x['visits']for u,w in visit['rot']if w>.32]
 alias=min([abs(math.remainder(p,u))/t for u,w in rot]+[99.])
 rv,rg,mg,em=bounds(star['t']);hz='conservative'if mg<v['flux']<rg else'optimistic'if em<v['flux']<rv else 'edge'
 # A score for triage only. Penalize the fitter's sensitivity to baseline,
 # leverage by one event or one campaign, neighboring spikes and timing aliases.
 z=.4*med('z')+.2*min(allz)+.4*med('drop')
 z-=max(0.,math.sqrt(med('chi'))-1.25)+max(0.,med('rms')-1.55)+max(0.,-med('worst')-.5)
 z-=1.50*frac+.6*(max(spikes)>9.)+.7*(med('maxshare')>.72)+.45*(alias<.85)+.65*(m['n']==2)
 z-=.75*(concurrence<len(star['train']))+.5*(dstar>2.5)+.6*(hz=='edge')
 return dict(epic=star['epic'],tid=star['tid'],sign=sg,p=p,first=v['first'],duration=t,n=m['n'],r=dstar,s=v['flux'],hz=hz,dr=v['dratio'],z=med('z'),drop=med('drop'),floor=min(allz),rms=med('rms'),worst=med('worst'),chi=med('chi'),peak=med('maxshare'),visits=concurrence,spike_frac=frac,maxspike=max(spikes),alias=alias,score=z)
def rank(stage,write_out=False):
 src,folder=getstage(stage)
 rows=[];controls=[];ledger=[];known=defaultdict(list)
 for v in csv.DictReader(open('design/history.csv')):
  if v['disposition']=='CONFIRMED'and v['default_flag']=='1'and v['pl_orbper']:known[int(v['epic'])].append(v)
 for e,r in src.roster().items():
  f=path(stage,e)
  if not f.exists():continue
  x=json.loads(gzip.decompress(f.read_bytes()))
  if r.control:
   for v in known[e]:
    a=[z for z in x['hits']if abs(z['period']/float(v['pl_orbper'])-1.)<.003 and (not v['pl_tranmid']or closest(z,v)[1]<z['duration'])]
    controls.append(dict(epic=e,name=v['pl_name'],ref=v['pl_orbper'],positive=any(u['sign']>0 for u in a),negative=any(u['sign']<0 for u in a)))
   continue
  ledger.append(dict(epic=e,ntrain=len(x['visits']),nhits=len(x['hits']),checked=len(x['eval'])))
  rows.extend(quality(x,q)for q in x['eval'])
 rows.sort(key=lambda x:-x['score'])
 for sg in (1,-1):
  seen=set();selected=[]
  for r in rows:
   e=r['epic']
   if r['sign']!=sg or e in seen or r['r']>2.65 or r['hz']=='edge':continue
   seen.add(e);selected.append(r)
  print(stage,sg,len(selected),'of',len(ledger),'adjudicable clocks')
  for a in selected[:8]:print(a['epic'],*[round(a[k],3)for k in 'p n r s dr z drop floor chi maxspike score'.split()],flush=True)
 if controls:print('controls',len(controls),sum(r['positive']for r in controls),sum(r['negative']for r in controls))
 if write_out:
  root=Path('findings',stage);save(root/'inventory.csv',ledger)
  if rows:save(root/'trials.csv',rows)
  if controls:save(root/'controls.csv',controls)
if __name__=='__main__':
 if sys.argv[1]=='run':run(sys.argv[2],*map(int,sys.argv[3:]))
 elif sys.argv[1]=='rank':rank(sys.argv[2],'--save'in sys.argv)
