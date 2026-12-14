"""Correlated reductions of K2 photons contribute a single consensus score per event."""
from optics_timing import process,OUT,save,roster,RES
from optics_plan import known
from search import CAD,STEP,code,KEYS,phase,templates,mad
from rescued_scan import base
from c5_sensitivity import event_windows,stat2
from shortlist import closest
from scipy.signal import find_peaks
from collections import Counter,defaultdict
import math,numpy as np

def views(data,mode):
 sets=defaultdict(list)
 for c,(initial,reduced)in data.items():
  for label,(t,y,k,sig)in reduced.items():
   if mode=='raw':y=initial[label][1]
   if mode=='mask':t,y=t[~k],initial[label][1][~k]
   if len(t)<220:continue
   sets[label].append((c,t,y,sig))
 return sets

def consensus(segments,d,ref,n):
 full=np.zeros((n,5));stamps=[]
 for c,curves in segments.items():
  parts=[]
  for k,v in curves.items():
   q=templates(v,c,ref,n,d)
   if q is not None:parts.append(q)
  if len(parts)<2:continue
  lo=min(x[0]for x in parts);hi=max(x[1]for x in parts)
  a=np.full((len(parts),hi-lo,4),np.nan)
  for j,(i,k,z,w,cov,s)in enumerate(parts):
   a[j,i-lo:k-lo,:]=np.column_stack((z,w,cov,s))
  avail=(a[:,:,1]>0)&(a[:,:,2]>.42)
  valid=avail.sum(axis=0)>=2
  if valid.sum()<100:continue
  b=np.where(avail[:,:,None],a,np.nan)[:,valid,:]
  z,w,cov,sc=np.nanmedian(b,axis=0).T
  # These are correlated estimates. Never add likelihood across pipelines.
  # Reduce the information assigned to samples with strong disagreement.
  delta=.5*(np.nanmax(b[:,:,0],axis=0)-np.nanmin(b[:,:,0],axis=0))
  scale=max(.92,mad(z))*np.maximum(1.,delta/(2.2+.45*np.abs(z)))
  ix=lo+np.flatnonzero(valid)
  full[ix,:]=np.column_stack((z/scale,w/scale,cov,sc,np.full_like(z,c)))
 return full

def scan(r,data):
 curves=views(data,'raw'if r.control else 'sub')
 seg=defaultdict(dict);t0=np.inf;t1=-np.inf
 for tag,times in curves.items():
  for c,t,y,sig in times:
   ss=base(t,y)
   if ss:
    seg[c][tag]=ss;t0=min(t0,ss[0][0]);t1=max(t1,ss[0][-1])
 n=int(round((t1-t0)/STEP))+1;assert 100<n<500000
 rows=[];isolated=[]
 for scale in (.39,.52,.67,.82,1.,1.21,1.49,1.83):
  d=max(CAD*1.28,r.dur_h/24*scale)
  lo=max(1.27 if r.control else r.pmin,r.prg*(d*24/(1.48*r.dur_h))**3)
  hi=min(79. if r.control else r.pmax,r.prg*(d*24/(.32*r.dur_h))**3)
  if hi<=lo:continue
  full=consensus(seg,d,t0,n)
  for sign in (1,-1):
   z=full[:,0]*sign
   peaks=find_peaks(z,height=2.02,distance=max(2,int(.70*d/STEP)))[0]
   peaks=peaks[(full[peaks,2]>.51)&(full[peaks,3]<4.)]
   ranked=peaks[np.argsort(-z[peaks])]
   for ix in ranked[:8]:
    v=full[ix];depth=z[ix]/v[1]
    isolated.append(dict(epic=r.epic,sign=sign,campaign=int(v[4]),time=t0+ix*STEP,duration=d,z=z[ix],depth=depth,
      radius=r.r*109.076*math.sqrt(1.e-6*depth),coverage=v[2],scatter=v[3]))
   if len(peaks)<2:continue
   ix=np.ascontiguousarray(np.sort(ranked[:84]),dtype='i4');top=18
   a=np.zeros((2*top,len(KEYS)))
   code().scan_k2(full.ctypes.data,n,ix.ctypes.data,len(ix),t0,STEP,d,lo,hi,float(sign),top,a.ctypes.data)
   for line in a[a[:,0]>0]:
    v=dict(zip(KEYS,map(float,line)));p=v['period']
    v.update(sign=sign,rp=r.r*109.076*math.sqrt(1.e-6*v['depth']),flux=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.)),dr=d*24/r.dur_h/(p/r.prg)**(1./3.))
    rows.append(v)
 keep=[];ones=[]
 for sign in (1,-1):
  a=[]
  for v in sorted((q for q in isolated if q['sign']==sign),key=lambda x:-x['z']):
   if any(abs(x['time']-v['time'])<.55*(x['duration']+v['duration'])for x in a):continue
   a.append(v)
   if len(a)>=7:break
  ones.extend(a)
  for pair in (True,False):
   selected=[]
   for v in sorted((q for q in rows if q['sign']==sign and (q['nev']==2)==pair),key=lambda q:-q['rank_score']):
    if not r.control and not (.25<v['rp']<2.90 and .34<v['dr']<1.5 and v['nc']==len(r.train)):continue
    if any(abs(q['first']-v['first'])<.5*v['duration']and abs(q['last']-v['last'])<.5*v['duration']and (pair or abs(q['period']-v['period'])<.65*v['duration'])for q in selected):continue
    selected.append(v)
    if len(selected)>=(14 if r.control else 5):break
   keep.extend(selected)
 return keep,ones

def test(v,series,degree=1,bound=4.,preserve=True):
 windows=event_windows(series,v,degree=degree,bound=bound,preserve=preserve)
 return stat2(windows,v)

def science(r,data,trials):
 results=[];detail=[];events=[]
 modes=('sub','mask','raw') if r.kind=='prior'else ('sub',)
 groups={m:views(data,m)for m in modes}
 for j,v in enumerate(trials):
  meta=dict(epic=r.epic,tid=r.tid,trial=j,sign=v['sign'])
  estimates=[];raw=[];masked=[];spikes=[]
  for mode,pipelines in groups.items():
   for tag,ls in pipelines.items():
    q,ev=test(v,ls)
    if not q:continue
    key=dict(**meta,mode=mode,source=tag)
    detail.append(dict(**key,**q))
    if mode=='sub':
     estimates.append(q)
     spikes.extend(x['adjacent_plus'if v['sign']==1 else 'adjacent_minus']for x in ev)
    elif mode=='raw':raw.append(q)
    else:masked.append(q)
    if mode=='sub'and v['mes']>5.3:events.extend(dict(**key,**x)for x in ev)
  if len(estimates)<2:continue
  def med(k,u=estimates):return np.median([q[k]for q in u])
  z=med('z');drop=med('drop');floor=min(q['z']for q in estimates)
  penalty=max(0.,math.sqrt(med('chi'))-1.25)+max(0.,med('rms')-1.4)+max(0.,-med('worst')-.7)
  penalty+=.50*(med('n')<3)+.55*(med('maxshare')>.75)+.55*(max(spikes)>6.)
  score=.38*z+.17*floor+.45*drop-penalty
  if r.kind=='prior':score-=min(2.,.4*max(0.,z-(med('z',masked)if len(masked)>=2 else 0.)-1.))
  results.append(dict(**meta,score=score,period=v['period'],first=v['first'],duration=v['duration'],flux=v['flux'],r=r.r*109.076*np.sqrt(max(0.,med('depth'))*1.e-6),n=med('n'),z=z,drop=drop,floor=floor,chi=med('chi'),adjacent=max(spikes),rms=med('rms'),raw=med('z',raw)if raw else None,masked=med('z',masked)if masked else None,mes=v['mes'],dr=v['dr']))
 return results,detail,events

def run():
 catalog=known();tested=[];single=[];ledger=[];control=[];hits=[];detail=[];events=[]
 for e,r in roster().items():
  data=process(e)[0];trials,one=scan(r,data)
  single.extend(one);hits.extend(dict(epic=e,trial=j,**v)for j,v in enumerate(trials))
  ledger.append(dict(epic=e,kind=r.kind,ntrials=len(trials),npeaks=len(one)))
  if r.control:
   for z in catalog[e]:
    if z['disposition']!='CONFIRMED':continue
    a=[v for v in trials if closest(v,z)[0]<.003 and (not z['pl_tranmid']or closest(v,z)[1]<v['duration'])]
    scores=[max([v['mes']for v in a if v['sign']==s]+[0.])for s in (1,-1)]
    control.append(dict(epic=e,name=z['pl_name'],p=z['pl_orbper'],dimming=scores[0],brightening=scores[1]))
  else:
   rows,checks,ev=science(r,data,trials)
   tested.extend(rows);detail.extend(checks);events.extend(ev)
   print(e,len(trials),len(rows),*[round(max([z['score']for z in rows if z['sign']==s]+[0.]),2)for s in (1,-1)],flush=True)
 tested.sort(key=lambda z:-z['score'])
 for name,a in [('inventory',ledger),('singles',single),('signed',hits),('controls',control),('measurements',detail),('trial_events',events),('candidates',tested)]:save(OUT/(name+'.csv'),a)
 print('control windows',len(control),*[sum(z[k]>0 for z in control)for k in ('dimming','brightening')],flush=True)
 for s in (1,-1):
  for q in [x for x in tested if x['sign']==s and x['r']<=2.55][:7]:
   print(s,q['epic'],*[round(q[k],3)for k in ('score','period','flux','r','n','z','drop','floor','chi','adjacent')],flush=True)
if __name__=='__main__':run()
