"""Disjoint test, identical locked calculations for dip, rise and known-planet trials."""
from filtering import *
from phase_uncertainty import predicted,attenuation,CAL
from freeze import load,sha,save
from scipy.special import ndtr,logsumexp
from scipy.stats import beta,norm
from dataclasses import dataclass
from collections import defaultdict
import hashlib,json,math,time,gzip
import family
PHASES=131071
LEGACY=29*64+4
LEGACY_CRITICAL=family.critical(LEGACY)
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
 fixed:float
 simple:float
 inv_err:float
 depth:float
 anchor:object
 likelihood:np.ndarray
 z_expected:np.ndarray
 def record(self):
  return dict(id=self.i,q=self.q,n=self.n,epoch=self.epoch,index=self.idx,local_start=self.start,local_end=self.end,channel=self.chan,size=len(self.ring),z=float(self.ring[self.idx]),weight=self.weight,alt_z=self.simple,sap_z=self.sap_z,fixed_z=self.fixed,precision=self.inv_err,depth=self.depth,catalogue=self.anchor)
def ready(k,source,aperture='pdc',unmask=False):
 known=mask(k,unmask)
 rows=[]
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
  rows.append((z,t,y,ys,sigma,a,b,u,v))
 return rows
def maps_quarter(inputs,k,remove):
 cache={}
 for w in ('pdc','sap'):
  cache[w]={int(u[0]['q']):u for u in ready(k,inputs,w,remove)}
 assert set(cache['sap'])==set(cache['pdc'])
 return cache
def model_input(root):
 p=root/'forecast'
 plan=load(p/'predictions.json');count=len(plan['clocks'])
 assert plan['shape']==[count,2,2048,6]
 assert plan['family']==family.spec(root,count)
 assert [v['id']for v in plan['clocks']]==list(range(count))
 raw=(p/'draws.f64').read_bytes();assert sha(raw)==plan['sha256']
 samples=np.frombuffer(raw,dtype='<f8').reshape(plan['shape'])
 return plan,samples
def profile(raw,b):
 z,w=raw
 values,counts=np.unique(b,return_counts=True);counts=counts/counts.sum()
 a=int(max(abs(values)));h=np.zeros(2*a+1);h[values+a]=counts
 apply=lambda v:np.correlate(v,h,'same')
 assert len(z)>len(h)
 den=np.maximum(1.e-30,apply(w*w))
 p=apply(z*w)/np.sqrt(den)
 ok=(apply((w>0.).astype(float))>=.8)&(w>0.)
 return p,ok
def normalize(z,ok):
 x=z[ok];med=float(np.median(x));scale=max(.55,mad(x))
 return np.clip((x-med)/scale,-8.,8.),scale
def truth(raw,loc,offset):
 z,w=raw
 ix=loc+offset
 valid=(ix>=0)&(ix<len(z))
 return np.where(valid,z[np.clip(ix,0,len(z)-1)],0.),np.where(valid,w[np.clip(ix,0,len(z)-1)],0.)
def trials_for_star(root,source,plan,draws,k):
 clocks=[v for v in plan['clocks']if v['KIC']==k]
 known=clocks[0]['known'];unmask=known['kepler_name'] if known else False
 grid=maps_quarter(source,k,unmask)
 assert all(u['prior']==clocks[0]['prior'] for u in clocks)
 assert sorted(i[0]['q']for i in source)==sorted(map(int,clocks[0]['prior'].split()))
 events=[];log=[]
 for q in map(int,clocks[0]['prior'].split()):
  slots=[(u,v)for u in clocks for v in u['estimate']['slots']if v['q']==q and v['eligible']]
  out=dict(KIC=k,q=q,slots=[(u['id'],v['n'])for u,v in slots],eligible=[],omitted=[])
  log.append(out)
  if not slots:out['status']='empty';continue
  if q not in grid['pdc']:out['status']='short';continue
  m,t,_,_,_,a,b,*_=grid['pdc'][q]
  g={};profiles=[];valid=np.ones(b-a+1,dtype=bool);invalid=False
  assert int(m['q'])==q
  for u,v in slots:
   i=u['id'];d=u['clock']['d'];n=v['n'];c=v['center'];j=int(round(c/STEP))-a
   for who in ['pdc','sap']:
    if (who,d)in g:continue
    _,_,_,_,sd,a1,b1,basis,signal=grid[who][q]
    assert (a1,b1)==(a,b)
    g[who,d]=estimate(basis,signal,sd,d)
   raw=g['pdc',d];sap=g['sap',d]
   if raw is None or sap is None:invalid=True;break
   best,first=draws[i]
   lag=np.rint(predicted(best,n)/STEP).astype(int)-j-a
   lag0=np.rint(predicted(first,n)/STEP).astype(int)-j-a
   if max(abs(lag).max(),abs(lag0).max())*2+1>=len(valid):invalid=True;break
   p,x=profile(raw,lag);b0,y=profile(raw,lag0);s,z=profile(sap,lag)
   valid&=x&y&z
   profiles.append((u,v,j,p,b0,s,raw,lag))
  pts=np.flatnonzero(valid)
  if invalid or len(pts)<400:out['status']='insufficient common support';continue
  block=np.floor(((pts+a)*STEP-CAL[q][0])/12.).astype(int)
  out.update(status='ok',calendar=len(valid),common=len(pts),support=sha(pts.astype('<i8').tobytes()))
  for u,v,j,p,b0,s,raw,lag in profiles:
   i=u['id'];n=v['n'];c=v['center'];d=u['clock']['d']
   if j<0 or j>=len(valid)or not valid[j]:
    out['omitted'].append([i,n,'center outside common support']);continue
   idx=int(np.searchsorted(pts,j));assert pts[idx]==j
   lo,hi=np.searchsorted(block,[block[idx],block[idx]+1]).tolist()
   if hi-lo<64:out['omitted'].append([i,n,'short local block']);continue
   adaptive,scale=normalize(p,valid);base=normalize(b0,valid)[0];ap=normalize(s,valid)[0];point=normalize(raw[0],valid)[0]
   z,w=truth(raw,j,lag);delta=draws[i,0,:,5]*w
   # Raw signed predictive and mirror likelihoods preserve the common D draw across slots.
   ll=np.stack([z*delta-.5*delta**2,-z*delta-.5*delta**2])
   sh,rho=attenuation(d)
   jt=np.rint(sh/STEP).astype(int)
   a0,cc=np.unique(lag,return_counts=True);cc=cc/cc.sum()
   rho0=np.interp((lag[:,None]-a0[None,:])*STEP,sh,rho,left=0.,right=0.)@cc
   rho1=float(max(.25,np.mean(rho0)))
   # Weight is held fixed under phase rotations; a quarter-wide noise estimate and D timing only.
   weight=float(np.median(raw[1][valid]))*math.sqrt(rho1)
   expected=delta*rho0/scale
   if known:
    pk=float(known['koi_period']);e0=float(known['koi_time0bk'])
    e=e0+pk*round((c-e0)/pk);jc=int(round(e/STEP))-a
    if 0<=jc<len(valid)and valid[jc]:anchor=float(point[np.searchsorted(pts,jc)])
    else:anchor=None
   else:anchor=None
   out['eligible'].append([i,n,float(scale),weight])
   events.append(Event(i,q,n,c,idx,lo,hi,(k,q),int(m['CHANNEL']),adaptive,weight,float(ap[idx]),float(point[idx]),float(base[idx]),float(raw[1][j]),float(raw[0][j]/raw[1][j]),anchor,ll,expected))
 return events,log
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
  total=np.zeros((len(active),n));high=np.zeros_like(total);low=np.zeros_like(total)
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
 # Two-sided exact 99% Clopper-Pearson interval. This describes finite simulation
 # uncertainty conditional on the fixed empirical rings. The unknown exchangeability
 # of real stellar noise, dates and detector behavior is outside this interval.
 n=len(x)-1;count=int(np.sum(x[1:]>=z-1.e-10))
 return dict(count=count,draws=n,p=(count+1)/(n+1),lower=float(beta.ppf(.005,count,n-count+1))if count>0 else 0.,
             upper=float(beta.ppf(.995,count+1,n-count))if count<n else 1.)
def assess(events,plan,N=PHASES,seed=60428379):
 count=len(plan['clocks']);arm=plan['family']
 assert count==arm['primary'] and arm['primary_tails']==2*count
 critical=arm['critical']
 by_id=[[ev for ev in events if ev.i==i]for i in range(count)]
 active=np.array([len(g)>=2 and len(set(e.q for e in g))>=2 for g in by_id])
 precision=np.array([np.linalg.norm([e.weight for e in g])if g else 1. for g in by_id])
 null={};support=[];flat={}
 for j,kind in enumerate(['quarter','local']):
  data,actual,share=permutations(events,active,precision,kind,N,seed+j)
  if j:assert np.allclose(actual,score)and np.allclose(share,dominance)
  score=actual.copy();dominance=share.copy();null[kind]=data
  for k,a in data.items():flat[kind+'_'+k]=a
 for i,g in enumerate(by_id):
  q=plan['clocks'][i];sg=q['clock']['sign'];assert sg in (-1,1)
  z=float(score[i]*sg)
  weights=np.asarray([e.weight for e in g]);prod=np.asarray([e.weight*e.ring[e.idx] for e in g])
  z0=float(prod.sum()/precision[i]);assert abs(z0-score[i])<1.e-8
  exposure=int(len(g));distinct=len({e.q for e in g})
  weighted=lambda key:float(sum(getattr(ev,key)*ev.weight for ev in g)/precision[i])
  sap=weighted('sap_z');point=weighted('fixed');simple=weighted('simple')
  anchors=[ev for ev in g if ev.anchor is not None]
  known=float(sum(ev.anchor*ev.weight for ev in anchors)/np.linalg.norm([ev.weight for ev in anchors]))if anchors else None
  ll=sum((ev.likelihood for ev in g),start=np.zeros((2,2048)))
  ratio=logsumexp(ll,axis=1)-np.log(ll.shape[1])
  exp=sum((ev.weight*ev.z_expected for ev in g),start=np.zeros(2048))/precision[i]
  per=scores=None
  def minimum(sgn,blocks):
   vals=[]
   for x in sorted(set(blocks)):
    ok=np.array([v!=x for v in blocks])
    vals.append(float(sgn*prod[ok].sum()/np.linalg.norm(weights[ok]))if np.any(ok) else 0.)
   return min(vals)if vals else 0.
  def tails(sgn):
   label='dimming'if sgn==1 else'brightening'
   t=z0*sgn;llr=float(ratio[0 if sgn==1 else 1])
   phase={k:confidence(a['both'],t) for k,a in null.items()}
   distinct_peaks={k:confidence(a[label],t) for k,a in null.items()}
   cut_t=minimum(sgn,list(range(len(g))));cut_q=minimum(sgn,[ev.q for ev in g])
   event_share=float(max((sgn*prod/t/precision[i]).tolist()))if t>0. else None
   q_share=float(share[i]) if t>0. else None
   p=min(1.,float(arm['primary_tails']*ndtr(-t)))
   strict_p=min(1.,float(arm['stress_tails']*ndtr(-t)))
   old_p=min(1.,float(2*LEGACY*ndtr(-t)))
   checks={'opportunity':bool(active[i]),'z':t>=critical,'bonferroni':p<=.01,
           'both_phase_tests':all(r['upper']<.01 for r in phase.values()),
           'event_fraction':event_share is not None and event_share<.75,
           'quarter_fraction':q_share is not None and q_share<.75,
           'omit_event':cut_t>=1.5,'omit_quarter':cut_q>=1.2,
           'alternate_clock':sgn*simple>=2.5,'point':sgn*point>=2.,
           'sap':sgn*sap>=2.5,'predictive':llr>=math.log(100.)}
   # Both higher penalties are additional stresses under the same conservative
   # phase maxima from every active clock. They can never rescue a primary miss.
   stricter=dict(checks,opportunity=bool(active[i]and exposure>=3),z=t>=arm['critical_stress'],bonferroni=strict_p<=.01)
   legacy=dict(stricter,z=t>=LEGACY_CRITICAL,bonferroni=old_p<=.01)
   return dict(strict=dict(p=strict_p,zcut=arm['critical_stress'],passed=all(stricter.values()),fail=[k for k,v in stricter.items()if not v]),
     historical_numeric=dict(p=old_p,zcut=LEGACY_CRITICAL,passed=all(legacy.values()),fail=[k for k,v in legacy.items()if not v]),
     label=label,z=t,sap=sgn*sap,alt=sgn*simple,fixed=sgn*point,omit_event=cut_t,omit_quarter=cut_q,max_event=event_share,max_quarter=q_share,bonferroni=p,log_predictive_vs_zero=llr,phase=phase,one_sign_phase=distinct_peaks,fail=[k for k,v in checks.items()if not v],passed=all(checks.values()))
  same=tails(sg);mirror=tails(-sg)
  support.append(dict(id=i,key=q['key'],KIC=q['KIC'],kind=q['kind'],sign=sg,P=q['clock']['P'],E=q['clock']['E'],events=exposure,quarters=distinct,channel_count=len(set(e.chan for e in g)),active=bool(active[i]),same=same,opposite=mirror,high_negative=bool(z< -3.),opposite_stronger=bool(z<0.),known_z=known,known_events=len(anchors),forecast_z=np.quantile(exp,[.05,.5,.95]).tolist(),chance_nominal=float(np.mean(ndtr(exp-critical)))if active[i] else 0.,events_detail=[ev.record()for ev in g]))
 controls=[v for v in support if v['kind']=='retrospective']
 assert len(controls)==3
 for v in controls:v['identified']=bool(plan['clocks'][v['id']]['identified'])
 total=sum(t['same']['passed']and t['identified']for t in controls)
 positive=sum(t['identified']and t['active']and min(t['same']['z'],t['same']['sap'])>=3. for t in controls)
 mirror=any(t['opposite']['passed']for t in support)or any(t['same']['passed']for t in support if t['sign']<0)
 calibrated=total>=1 and positive>=2 and not mirror
 for r in support:
  r['recovered']=bool(r['same']['passed'])
  r['science_review']=bool(r['kind']=='science' and r['sign']==1 and r['recovered']and calibrated)
 return dict(controls_passed=total,controls_supported=positive,mirror_excess=mirror,calibrated=calibrated,
             retained=[r['key']for r in support if r['science_review']],critical=critical,draws=N,family=arm,seed=seed,
             results=support,phase_summary={k:dict(sha256=sha(a.astype('<f8').tobytes()),observed=float(a[0]),quantiles=np.quantile(a[1:],[.5,.90,.95,.99,.999,1.]).tolist())for k,a in flat.items()}),flat
def score(root,inputs,phases=PHASES,seed=60428379):
 p,w=model_input(root)
 assert sorted(inputs)==sorted({q['KIC']for q in p['clocks']})
 ev=[];log=[]
 for k in sorted(inputs):
  u,h=trials_for_star(root,inputs[k],p,w,k);ev.extend(u);log.extend(h)
 result,null=assess(ev,p,phases,seed);result['exposure']=log
 return result,null
def freeze_scores(destination,result,null):
 destination.mkdir(exist_ok=True)
 save(destination/'scores.json',result)
 with (destination/'phase.npz').open('xb')as f:np.savez_compressed(f,**null)
