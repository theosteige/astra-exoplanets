"""Fixed family of signed, post-selection comparisons on disjoint quarters. No optimization here."""
from family_power import *
from scipy.stats import beta
from dataclasses import dataclass
from collections import defaultdict
import hashlib
from filtering import estimate
PHASES=131071
ANCHORS={9411412,8282651}
@dataclass
class Event:
 i:int
 q:int
 n:int
 epoch:float
 idx:int
 start:int
 end:int
 key:tuple
 chan:int
 ring:np.ndarray
 weight:float
 sap_z:float
 sap_w:float
 strict_z:float
 strict_w:float
 def values(self):
  return dict(q=self.q,n=self.n,t=self.epoch,index=self.idx,block_end=self.end,block_start=self.start,channel=self.chan,total=len(self.ring),z=float(self.ring[self.idx]),w=self.weight,sap_z=self.sap_z,sap_w=self.sap_w,strict_z=self.strict_z,strict_w=self.strict_w)
def ready(k,source,aperture='pdc',unmask=False,strict=False):
 # Anchor-only view omits just the named hard mask at its published ephemeris.
 # Science uses every mask. A second reduction doubles the excluded windows.
 if unmask:
  catalogue=[z for z in rows(BASE/'masks.csv')if int(z['kepid'])==k and z['mode']=='hard']
  assert sum(z['label']==unmask for z in catalogue)==1 and len(catalogue)==len(mask(k))
  known=[w for w,z in zip(mask(k),catalogue)if z['label']!=unmask]
 else:known=mask(k)
 if strict:known=[(p,e,2*w)for p,e,w in known]
 rows0=[]
 for z,t,s,p in source:
  valid=np.ones(len(t),bool)
  for per,ep,d in known:valid&=abs(residual(t,per,ep))>d
  if valid.sum()<100:continue
  t,p,s=t[valid],p[valid],s[valid]
  if min(np.median(p),np.median(s))<=0.:continue
  crowd=np.clip(z['CROWDSAP']or 1.,.15,1.)
  y=1e6*(1.-p/np.median(p))
  ys=1e6*(1.-s/np.median(s))/crowd
  if aperture=='sap':y=ys.copy()
  j=np.rint(t/STEP).astype(int)
  assert np.all(np.diff(j)>0)
  delta=np.diff(y)[np.diff(j)==2]
  if len(delta)<90:continue
  sigma=max(3.,mad(delta)/2**.5)
  # Clip only isolated cadence spikes relative to both adjacent samples, on both signs.
  med=median_filter(y,size=3,mode='nearest');rob=med+np.clip(y-med,-6.5*sigma,6.5*sigma)
  a,b=int(j[0]),int(j[-1]);ix=j-a
  u=np.zeros(b-a+1);u[ix]=1.
  v=np.zeros_like(u);v[ix]=rob
  rows0.append((z,t,y,ys,sigma,a,b,u,v))
 return rows0
def groupmap(items,widths):
 out={}
 for meta,t,y,s,sd,a,b,u,v in items:
  out[meta['q']]=dict(start=a,stop=b,channel=meta['CHANNEL'],grid={})
  for d in widths:
   val=estimate(u,v,sd,d)
   if val is None:val=(np.zeros_like(u),np.zeros_like(u))
   out[meta['q']]['grid'][d]=val
 return out
def entry(grid,q,d,c):
 if q not in grid:return 0.,0.
 i=c-grid[q]['start'];v=grid[q]['grid'][d]
 if not 0<=i<len(v[0]):return 0.,0.
 return float(v[0][i]),float(v[1][i])
def evaluate_target(k,series,plan):
 known=plan[0]['known']
 positive=ready(k,series,unmask=known['label'])
 ev,control=safe(positive,known)
 _,mirror=safe(positive,dict(known,sign=-1))
 if control.get('events',0)>=2:assert abs(control['nominal']+mirror['nominal'])<1.e-8
 widths=sorted(set(m['clock']['d']for m in plan))
 pdc=groupmap(ready(k,series),widths)
 sap=groupmap(ready(k,series,aperture='sap'),widths)
 hard=groupmap(ready(k,series,strict=True),widths)
 grouped=defaultdict(list)
 for m in plan:
  for x in m['slots']:
   if x['eligible']:grouped[x['q']].append((m,x))
 events=[];log=[]
 for q in sorted(grouped):
  targets=grouped[q]
  if q not in pdc:
   log.append(dict(k=k,q=q,total=0,eligible=len(targets),active=0,reason='absent or inadequate'))
   continue
  a,b=CAL[q];table=pdc[q];t0=table['start'];start=len(events)
  window=set(m['clock']['d'] for m,x in targets)
  # A purely geometric common support, with centering on the half-cadence grid.
  valid=np.logical_and.reduce([table['grid'][d][1]>0. for d in window])
  points=np.flatnonzero(valid)+t0
  points=points[(points*STEP>a)&(points*STEP<b)]
  if not len(points):
   log.append(dict(k=k,q=q,total=0,eligible=len(targets),active=0,reason='no common support'))
   continue
  block=np.floor((points*STEP-a)/12.).astype(int)
  counts=np.bincount(block)
  ok=counts[block]>=120
  points=points[ok];block=block[ok];rings={d:np.clip(table['grid'][d][0][points-t0],-8.5,8.5)for d in window}
  for m,x in targets:
   d=m['clock']['d'];c=int(np.floor(x['epoch']/STEP+.5));j=int(np.searchsorted(points,c))
   if j>=len(points)or points[j]!=c:continue
   lo=int(np.searchsorted(block,block[j]));hi=int(np.searchsorted(block,block[j],side='right'))
   assert hi-lo>=120 and 0<=lo<=j<hi<=len(points)
   _,w=entry(pdc,q,d,c);z2,w2=entry(sap,q,d,c);z3,w3=entry(hard,q,d,c)
   assert w>0. and len(rings[d])==len(points) and np.all(np.isfinite(rings[d]))
   events.append(Event(m['id'],q,x['n'],x['epoch'],j,lo,hi,(k,q),table['channel'],rings[d],w,z2,w2,z3,w3))
  log.append(dict(k=k,q=q,total=len(points),eligible=len(targets),active=len(events)-start,windows=sorted(window),
   support_sha=hashlib.sha256(points.astype('<i8').tobytes()).hexdigest()))
 return events,dict(required=k in ANCHORS,control=control,mirror=mirror,known=known,events=ev,geometry=log,pass_control=bool(control.get('nominal',0.)>=5. and control.get('sap_z',0.)>=3. and control.get('quarters',0)>=2))
def permutations(events,active,precision,kind,N,seed):
 # One integer shift per star and quarter, or per 12-day block. All signs, durations,
 # weights, event indices and trial IDs are held in common. Replicate zero is no shift.
 assert kind in ('quarter','local')
 ns=N+1;peak=np.zeros(ns);dimming=np.zeros(ns);bright=np.zeros(ns)
 rng=np.random.default_rng(seed)
 groups=defaultdict(list)
 keys=sorted(set(ev.key for ev in events))
 for ev in events:
  groups[ev.key].append(ev)
 index=np.flatnonzero(active)
 for offset in range(0,ns,4096):
  n=min(ns-offset,4096)
  total=np.zeros((FAMILY,n));high=np.zeros_like(total);low=np.zeros_like(total)
  for key in keys:
   by=groups[key];qtot=defaultdict(lambda:np.zeros(n));cache={}
   for ev in by:
    lo,hi=(ev.start,ev.end)if kind=='local'else (0,len(ev.ring))
    if (lo,hi)not in cache:
     roll=rng.integers(0,hi-lo,size=n)
     if not offset:roll[0]=0
     cache[lo,hi]=roll
    roll=cache[lo,hi]
    value=ev.ring[lo+(ev.idx-lo+roll)%(hi-lo)]
    qtot[ev.i]+=ev.weight*value
   for i,g in qtot.items():
    total[i]+=g
    high[i]=np.maximum(high[i],g);low[i]=np.minimum(low[i],g)
  if offset==0:
   truth=total[:,0]/precision;share=np.where(total[:,0]>=0.,high[:,0],-low[:,0])/np.maximum(abs(total[:,0]),1.e-20)
  # A largest positive share under 75% forces two supporting quarters for that sign.
  hit=np.where(high<.75*total,total,0.)/precision[:,None]
  inv=np.where(low>.75*total,-total,0.)/precision[:,None]
  if len(index):
   dimming[offset:offset+n]=np.max(hit[index],axis=0)
   bright[offset:offset+n]=np.max(inv[index],axis=0)
 peak=np.maximum(dimming,bright)
 return dict(both=peak,dimming=dimming,brightening=bright),truth,share
def confidence(x,z):
 # Positive exact one-sided 99% Clopper-Pearson upper bound on finite-MC exceedance.
 n=len(x)-1;count=int(np.sum(x[1:]>=z-1.e-10))
 return dict(count=count,draws=n,p=(count+1)/(n+1),upper=float(beta.ppf(.99,count+1,n-count))if count<n else 1.)
def predictive(m,events,params):
 # Gaussian working comparison at unshifted matched-filter centers only.
 d=m['clock']['d'];sg=m['clock']['sign']
 if not events:return {}
 cycle=np.asarray([ev.n for ev in events]);de,dp,depth=params.T
 ell=de[:,None]+dp[:,None]*cycle[None,:]
 rng=np.random.default_rng(897322+m['id'])
 noise=.50*rng.normal(size=ell.shape)/24.
 out={}
 for scenario,delta,scale in [('nominal',ell,1.),('stress',ell+noise,.75/1.25)]:
  atten=np.interp(delta,*autocorr(d),left=0.,right=0.)
  mu=atten*depth[:,None]*scale
  stats={}
  for label in ['pdc','sap']:
   if label=='pdc':z=np.asarray([ev.ring[ev.idx]for ev in events]);w=np.asarray([ev.weight for ev in events])
   else:z=np.asarray([ev.sap_z for ev in events]);w=np.asarray([ev.sap_w for ev in events])
   md=mu*w[None,:]
   ll=md@z;penalty=.5*np.sum(md**2,axis=1)
   stats[label]=dict(dimming=float(logsumexp(ll-penalty)-math.log(len(ll))),brightening=float(logsumexp(-ll-penalty)-math.log(len(ll))),projected_z=quantile(md@w/max(np.linalg.norm(w),1.e-20)))
  out[scenario]=stats
 return out
def summarize(inputs,plan,params,phases=PHASES,seed=4649201):
 assert len(plan)==FAMILY and list(range(FAMILY))==[u['id']for u in plan]
 events=[];diagnostics={};by=defaultdict(list)
 for k in sorted(inputs):
  subset=[m for m in plan if m['KIC']==k]
  assert len(subset)==32
  items,d=evaluate_target(k,inputs[k],subset)
  events+=items;diagnostics[str(k)]=d
 for ev in events:by[ev.i].append(ev)
 precision=np.asarray([max(1.e-12,math.sqrt(sum(v.weight**2 for v in by[i])))for i in range(FAMILY)])
 active=np.asarray([len(set(v.q for v in by[i]))>=2 for i in range(FAMILY)])
 raw={};null={}
 for name,off in [('quarter',0),('local',12)]:
  rates,score,ratio=permutations(events,active,precision,name,phases,seed+off)
  if not off:stat,share=score,ratio
  else:assert np.allclose(stat,score)and np.allclose(share,ratio)
  raw[name]=rates['both']
  null[name]={}
  for g,x in rates.items():
   null[name][g]=dict(B=phases,maximum=float(x[0]),quantiles=[float(q)for q in np.quantile(x[1:],[.5,.9,.95,.99,.995,.999])],sha256=hashlib.sha256(x.astype('<f8').tobytes()).hexdigest(),tail=confidence(x,x[0]))
 results=[]
 for m in plan:
  i=m['id'];k=m['KIC'];sg=m['clock']['sign'];events=by[i]
  z=float(stat[i]);assert abs(z-sum(v.weight*v.ring[v.idx]for v in events)/precision[i])<1.e-8
  evidence=abs(z)if active[i]and share[i]<.75 else 0.
  def alternate(e):
   delta=sum(w*v for w,v in e);information=sum(w*w for w,v in e)
   return float(delta/math.sqrt(information))if information>0. else 0.
  sap=alternate([(t.sap_w,t.sap_z)for t in events]);strict=alternate([(t.strict_w,t.strict_z)for t in events])
  p={q:confidence(x,evidence)for q,x in raw.items()}
  metrics=predictive(m,events,params[i])
  # Original selection failed. Any follow-up excess must survive both signs and all clocks.
  global_controls=all(diagnostics[str(a)]['pass_control']for a in ANCHORS)
  sign=float(np.sign(z))
  paired=sum(sum(a.weight*a.ring[a.idx] for a in events if a.q==q)*sign>0 and
             sum(a.sap_w*a.sap_z for a in events if a.q==q)*sign>0 for q in set(a.q for a in events))
  two_needed=len(events)==2 or sum(1 for x in m['slots']if x['eligible'])==2
  strict_q=len(set(v.q for v in events if v.strict_w>0.))
  pair_pass=(not two_needed)or(len(events)>=2 and abs(z)>5.3 and all(sign*t.ring[t.idx]>3. for t in events))
  common=dict(geometry=bool(active[i]),dominance=bool(share[i]<.75),normal=bool(evidence>=CRIT),
   phase=bool(all(h['upper']<ALPHA for h in p.values())),sap=bool(np.sign(z)*sap>=3.),expanded_mask=bool(strict_q>=2 and sign*strict>=2.5),
   matched_quarters=bool(paired>=2),sparse_events=bool(pair_pass),positive_controls=global_controls)
  passed=all(common.values())
  original='dimming'if sg==1 else 'brightening'
  expectation=metrics['nominal']['pdc']['projected_z'][2]if metrics else 0.
  strong=bool(active[i]and expectation>=3.0)
  against=bool(strong and global_controls and all(metrics[s]['pdc'][original]<-math.log(10.)for s in ('nominal','stress')))
  tag='same-sign excess' if passed and sg*z>0 else 'opposite-sign excess' if passed else 'disfavors conditional template' if against else 'no excess at useful coverage' if strong else 'low sensitivity or coverage'
  result=dict(key=m['key'],sign=sg,discovery_pass=m['discovery_pass'],z=z,signed_z=z*sg,sap_z=sap,strict_z=strict,precision=float(precision[i]),phase=p,
   events=[v.values()for v in events],n=len(events),quarters=len(set(v.q for v in events)),dominance=float(share[i]),criteria=common,excess=passed,status=tag,predictive=metrics)
  results.append(result)
 return dict(phases=phases,seed=seed,global_controls=global_controls,science=results,controls=diagnostics,null=null,active=int(active.sum()))
