"""Test whether the apparent dips track breaks in spacecraft pointing.

Model each uninterrupted cadence run with a free constant. A second diagnostic
gives each such run its own slope. Both signs, controls and discovery candidates
use the same calculations. These tests can erase real transits if a candidate
coincides with a single complete run. The retained information is reported.
"""
from rescued_scan import *
from joint import shape,win
from functools import lru_cache
from scipy.linalg import eigh

def inverse_residual(K,X):
 # Project additional nuisance regressors through the existing baseline.
 Q=K@X
 z=X.T@Q;w,U=eigh((z+z.T)*.5,check_finite=False)
 use=w>max(1.e-20,w.max(initial=0.)*1.e-9)
 if not use.any():return K
 C=(Q@U[:,use])/np.sqrt(w[use])[None,:]
 return K-C@C.T
def make_runs(stage,e):
 src,_=getstage(stage);res=[]
 for c in src.roster()[e].train:
  p,m=src.source(e,c)
  with np.load(p)as d:t,f,q=d['t'],d['f'],d['q']
  live=np.isfinite(f)&(f>0)&((q&1130799)==0)
  tt=t[live];y=(f[live]/np.median(f[live])-1.)*1.e6
  if len(tt)<200:continue
  jumps=t[(q&1572864)!=0]
  edges=.5*(tt[:-1]+tt[1:])[np.diff(tt)>1.5*CAD]
  gap=np.unique(np.r_[jumps,edges])
  sig=max(8.,mad(np.diff(y)[np.diff(tt)<1.5*CAD])/math.sqrt(2.))
  res.append((c,tt,y,sig,gap,q[live]))
 return res
def event(t,y,sig,gap,flags,tc,d,sign):
 n=max(.16,4*d)
 if np.sum(abs(t-tc)<n)<8:return
 a=win(t,y,sig,tc,d,1,4.)
 if not a:return
 h=shape(a.x,d)
 j=np.searchsorted(gap,a.x+tc)
 W=np.eye(len(np.unique(j)))[np.unique(j,return_inverse=True)[1]]
 allK=[a.K,inverse_residual(a.K,W),inverse_residual(a.K,np.hstack([W,(a.x/n)[:,None]*W]))]
 idx=np.searchsorted(t,a.x+tc-1.e-6);assert np.max(abs(t[idx]-a.x-tc))<1.e-5
 term=h>.10
 if not term.any():return
 maxflag=int(np.bitwise_or.reduce(flags[idx][term]))
 concentration=float(np.max(h*h)/(h@h))
 delta=(gap-tc)/d
 near=float(np.min(abs(delta),initial=99.))
 edge=float(np.min(abs(abs(delta)-.5),initial=99.))
 resp=dict(tc=tc,n=int(term.sum()),flag=maxflag,largest=concentration,nearest=near,contact=edge,
     coverage=float(h.sum()*CAD/d),jumps=int(np.count_nonzero(abs(delta)<.5)),blocks=int(W.shape[1]))
 for k,K in enumerate(allK):
  A=float(max(h@K@h,0.));B=float(-sign*h@K@a.y)
  if k==0:ref=A
  if A<ref*.01 or A<1.e-17:A=B=0.
  resp.update({f'z{k}':B/max(math.sqrt(A),1.e-12),f'd{k}':B/max(A,1.e-24),f'info{k}':A,f'ratio{k}':A/max(ref,1.e-24)})
 return resp
def all_windows(data,v):
 e,p,d,sg=[v[k]for k in ('first','period','duration','sign')]
 events=[]
 for c,t,y,sig,gap,fl in data:
  lo=math.ceil((t[0]-e-.5*d)/p);hi=math.floor((t[-1]-e+.5*d)/p)
  for j in range(lo,hi+1):
   q=event(t,y,sig,gap,fl,e+j*p,d,sg)
   if q:events.append(dict(camp=c,cycle=j,**q))
 if len(events)<2:return {},events
 out=dict(nev=len(events),nblocks=sum(a['blocks']for a in events),with_reset=sum(a['jumps']>0 for a in events),
          near_contact=sum(a['contact']<.18 for a in events),severe_flag=sum(bool(a['flag']&4194304)for a in events),
          min_n=min(a['n']for a in events),max_single=max(a['largest']for a in events))
 for k in range(3):
  a=np.array([v[f'info{k}']for v in events]);b=np.array([v[f'd{k}']for v in events])*a
  i=np.argmax(b/np.maximum(1.e-12,np.sqrt(a)));drop=np.arange(len(a))!=i
  if k==0:base=a.sum()
  z=b.sum()/max(1.e-12,np.sqrt(a.sum()));h=b.sum()/max(1.e-24,a.sum())
  q=((b-a*h)**2/np.maximum(1.e-24,a)).sum()/max(1,(a>0.).sum()-1)
  out.update({f'z{k}':float(z),f'depth{k}':float(h),f'ratio{k}':float(a.sum()/max(1.e-24,base)),f'drop{k}':float(b[drop].sum()/max(1.e-12,np.sqrt(a[drop].sum()))),f'chi{k}':float(q)})
 return out,events
def prior_selection(stage,x):
 if not x['star']['epic']:return
 if stage=='everest' and sample()[x['star']['epic']].control:
  for ref in csv.DictReader(open('findings/positive.csv')):
   if int(ref['epic'])!=x['star']['epic']or ref['found']!='True':continue
   v={a:float(ref[a])for a in ['first','last','period','duration','sign']}
   yield ref['name'],v,100.
  return
 for q in x['eval']:
  a=quality(x,q);v=q['v']
  if a['r']>2.85 or a['dr']>1.35 or a['hz']=='edge' or a['score']<2.8:continue
  yield '',v,a['score']
def evaluate_stage(stage,persist=False):
 src,_=getstage(stage);result=[];events=[]
 for e,r in src.roster().items():
  f=path(stage,e)
  if not f.exists():continue
  x=json.loads(gzip.decompress(f.read_bytes()))
  chosen=list(prior_selection(stage,x))
  if not chosen:continue
  data=make_runs(stage,e)
  for label,v,rating in chosen:
   q,ev=all_windows(data,v)
   if not q:continue
   z=dict(epic=e,tid=r.tid,control=label,sign=int(v['sign']),first=v['first'],p=v['period'],d=v['duration'],base_score=rating)
   rad=109.076*r.r*math.sqrt(max(q['depth1'],0.)*1.e-6)
   s=r.lum/((v['period']/365.256)**(4/3)*r.mass**(2/3))
   score=.34*min(q['z0'],q['z1'])+.22*min(q['z1'],q['z2'])+.24*min(q['drop0'],q['drop1'])+.20*min(12.,rating)
   score-=max(0.,math.sqrt(max(q['chi0'],q['chi1']))-1.35)+.6*(q['nev']==2)+.6*(q['min_n']<3)+.6*(q['ratio1']<.23)+.55*(rad>2.5)
   score-=.75*q['near_contact']/q['nev']+.75*q['severe_flag']/q['nev']
   result.append(dict(**z,**q,rp=rad,flux=s,score=score));events.extend(dict(**z,**a)for a in ev)
 result.sort(key=lambda x:-x['score'])
 if persist:
  base=Path('findings',stage)
  if result:save(base/'reset.csv',result);save(base/'reset_events.csv',events)
 print('guard',stage,'count',len(result),'old controls',sum(bool(a['control'])for a in result))
 for sg in (1,-1):
  seen=set();print('polarity',sg,flush=True)
  for v in result:
   if v['sign']!=sg or v['epic']in seen or v['control']or v['chi1']>4.5 or not .30<v['rp']<2.65 or v['max_single']>.73:continue
   print(v['epic'],*[round(v[k],3)for k in 'p nev rp flux z0 z1 z2 drop1 chi1 ratio1 score'.split()],flush=True)
   seen.add(v['epic'])
   if len(seen)>=10:break
if __name__=='__main__':evaluate_stage(sys.argv[1],'--save'in sys.argv)
