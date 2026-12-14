"""Power planning only. Inputs are discovery data and the already-registered public approximate calendar."""
from diagnostic import *
from design import save
from scipy.special import log_ndtr,ndtr,ndtri,logsumexp
from scipy.stats import norm
import functools
CAL={int(v['q']):(float(v['start']),float(v['end']))for v in rows(BASE/'calendar.csv')}
ALPHA=.01
FAMILY=160
TRIALS=2*FAMILY
CRIT=float(norm.isf(ALPHA/TRIALS))
HIGHLIGHT={v['key']for v in rows(BASE/'evidence_stress.csv')}
def quantile(a):
 return [float(x)for x in np.quantile(a,[.025,.16,.50,.84,.975])]
@functools.lru_cache(None)
def autocorr(d):
 # Complete-cadence quadratic baseline model. Analytic cadence blurring via oversampling.
 dt=np.arange(-3.2*d,3.2*d+STEP/2,STEP/2)
 v=np.stack([np.ones_like(dt),dt/d,(dt/d)**2]).T
 h=shape(dt,d);h-=v@np.linalg.lstsq(v,h,rcond=None)[0]
 lag=np.linspace(-2.,2.,181)*d
 rho=shape(dt[:,None]-lag[None,:],d).T@h/(h@h)
 return lag,rho
def conditional(data,u,rng,nsim):
 # Conditional on a local clock and duration. Keep exactly the original usable D events.
 ev,s=safe(data,u);p,e,d,sign=map(u.get,['P','E','d','sign'])
 assert not u['k']
 local={m['q']:(t,y,sd)for m,t,y,_,sd,*_ in data}
 nmax=max(1,max([abs(x['n'])for x in ev],default=1))
 # Independent uniform clock displacements at the earliest and latest symmetric span.
 a,b=np.meshgrid(np.linspace(-.72*d,.72*d,49),np.linspace(-.72*d,.72*d,49))
 delta_e=.5*(a.ravel()+b.ravel());delta_p=.5*(b.ravel()-a.ravel())/nmax
 numer=np.zeros_like(delta_e);denom=numer.copy()
 for obs in ev:
  x,y,sd=local[obs['q']];x=x-obs['t']
  good=abs(x)<3.2*d
  x,y=x[good],sign*y[good]
  f=np.stack([np.ones_like(x),x/d,(x/d)**2]).T
  shift=np.linspace(-.72*d,.72*d,97)
  profile=shape(x[:,None]-shift[None,:],d)
  profile-=f@np.linalg.lstsq(f,profile,rcond=None)[0]
  signal=profile.T@y;info=np.sum(profile**2,axis=0)
  scale=max(.90*sd,obs['error']*np.sqrt(info[48]))
  de=delta_e+obs['n']*delta_p
  numer+=np.interp(de,shift,signal)/scale**2
  denom+=np.interp(de,shift,info)/scale**2
 # Broad half-normal amplitude prior in ppm. This is not model selection or an occurrence prior.
 denom+=1./1200.**2
 zv=numer/np.sqrt(denom)
 logw=.5*zv**2+log_ndtr(zv)-.5*np.log(denom)
 w=np.exp(logw-logsumexp(logw))
 ids=rng.choice(len(w),nsim,p=w)
 de,dp=delta_e[ids],delta_p[ids]
 z0=zv[ids];f=ndtr(-z0)
 depth=(z0+ndtri(np.minimum(.9999999999,f+(1-f)*rng.random(nsim))))/np.sqrt(denom[ids])
 assert np.min(depth)>=0. and np.all(np.isfinite(depth))
 return ev,s,de,dp,depth,dict(n=len(ev),boundary=float(w.reshape(a.shape)[np.maximum(abs(a),abs(b))>.60*d].sum()),z_center=float(zv[len(zv)//2]),z_best=float(zv.max()),epoch_h=quantile(24*de),period_h=quantile(24*dp),depth_ppm=quantile(depth),correlation=float(np.corrcoef(de,dp)[0,1]))
def possible(r,u,de,dp):
 k=int(r['KIC']);p,e,d=u['P'],u['E'],u['d'];out=[]
 for q in map(int,r['test'].split()):
  a,b=CAL[q]
  for c in centers(u,a,b):
   n=round((c-e)/p);base=float(24*(min(c-a,b-c)))
   near=float(24*min(abs(residual(c,pb,eb))-width for pb,eb,width in mask(k)))
   actual=c+de+n*dp
   good=(actual>a+1.1*d)&(actual<b-1.1*d)
   for pb,eb,width in mask(k):good&=abs(residual(actual,pb,eb))>width+.35*d
   out.append(dict(q=q,n=n,epoch=float(c),margin_h=base,mask_h=near,eligible=bool(base>24*1.1*d and near>24.*.35*d),open_fraction=float(np.mean(good)),spread_h=quantile(24*(actual-c))))
 return out
def projection(q,data,u,rng,nsim):
 ev,s,de,dp,depth,posterior=conditional(data,u,rng,nsim)
 slots=possible(q,u,de,dp)
 active=[y for y in slots if y['eligible']]
 n=len(active);nq=len({v['q']for v in active});d=u['d']
 confidence=dict(fixed=0.,spread=0.,joint=0.,stress=0.)
 if len(ev)<2 or not n:
  return dict(n=n,nq=nq,covered=False,z=0.,sap=0.,**confidence),dict(calendar=slots,posterior=posterior)
 # Equal weight per nominal opening. Scale the D mean variance to a single transit.
 se=s['uncertainty']*math.sqrt(len(ev));ss=s['sap_unc']*math.sqrt(len(ev))
 z=s['mean']*math.sqrt(n)/se;zs=s['sap']*math.sqrt(n)/ss
 cycles=np.array([t['n']for t in active])
 shift=de[:,None]+dp[:,None]*cycles
 # No actual held-out information. Apply only the already public windows to the draws.
 covered=np.ones_like(shift,dtype=bool)
 for j,w in enumerate(active):
  t=shift[:,j]+w['epoch'];a,b=CAL[w['q']]
  covered[:,j]&=(a+1.1*d<t)&(t<b-1.1*d)
  for p0,e0,r0 in mask(int(q['KIC'])):covered[:,j]&=abs(residual(t,p0,e0))>r0+.35*d
 lag,auto=autocorr(d)
 area=np.interp(shift,lag,auto,left=0.,right=0.)*covered
 # Use the discovery clock, never a best shift on a withheld series.
 results={}
 for name,lost,noise in [('fixed',shift*0.,1.),('spread',shift,1.),('joint',shift,1.),('stress',shift+rng.normal(0.,.50/24.,shift.shape),1.25)]:
  scale=np.full(nsim,s['mean']) if name in ('fixed','spread')else depth
  if name=='stress':scale=.75*scale
  values=np.interp(lost,lag,auto,left=0.,right=0.)
  if name!='fixed':values*=covered
  scores=values*scale[:,None]/(se*noise)
  signal=scores.sum(axis=1)/math.sqrt(n)
  obs=scores+rng.normal(size=scores.shape)
  quarter=np.array([w['q']for w in active]);m=np.stack([obs[:,quarter==qj].sum(1)for qj in np.unique(quarter)],axis=1)
  ok=(obs.sum(1)/math.sqrt(n)>=CRIT)&((m>0.).sum(axis=1)>=2)&(m.max(axis=1)<.75*m.sum(axis=1))
  if n==2:ok&=(obs.min(1)>=3.)&(obs.sum(1)/math.sqrt(n)>=5.3)
  if nq<2:ok[:]=False
  confidence[name]=float(np.mean(ok))
  results[name]=dict(snr=quantile(signal),power=confidence[name])
 return dict(n=n,nq=nq,covered=nq>=2,z=z,sap=zs,atten=float(area.mean()),draw_z=results['joint']['snr'][2],stress_z=results['stress']['snr'][2],**confidence),dict(calendar=slots,posterior=posterior,scenarios=results,depth_se=se,sap_se=ss)
def run():
 signed=allocation()[0];rounds={};items=[];schedule=[]
 for k,r in signed.items():
  if not int(r['science']):continue
  v,data=discovery(k)
  for family in ('linear_dip','linear_bright'):
   for idx,u in enumerate(v[family]):
    key=f'{k}_{family}_{idx}';first=key in HIGHLIGHT
    rng=np.random.default_rng(64391000+len(items))
    gamma,det=projection(r,data,u,rng,32768 if first else 3072)
    rounds[key]=det
    a=dict(key=key,KIC=k,first=int(first),P=u['P'],epoch=u['E'],hours=24*u['d'],sign=u['sign'],nD=det['posterior']['n'],**gamma)
    items.append(a)
    for x in det['calendar']:
     schedule.append(dict(key=key,q=x['q'],n=x['n'],E=x['epoch'],margin_h=x['margin_h'],mask_h=x['mask_h'],opening=int(x['eligible']),prob=x['open_fraction'],lo95_h=x['spread_h'][0],hi95_h=x['spread_h'][-1]))
    if first:print(key,' '.join(str(x['q'])for x in det['calendar']if x['eligible']),*[round(float(gamma.get(i,0.)),3)for i in ['n','nq','z','sap','atten','draw_z','stress_z','joint','stress']],flush=True)
 assert len(items)==FAMILY and len(HIGHLIGHT)==6
 save(BASE/'nominal_epochs.csv',schedule)
 names=list(dict.fromkeys(k for x in items for k in x));save(BASE/'nominal.csv',[{k:v.get(k,'')for k in names}for v in items])
 (BASE/'projection.json.gz').write_bytes(gzip.compress(json.dumps(dict(allocation=H,family=FAMILY,tails=TRIALS,threshold=CRIT,details=rounds),separators=(',',':'),allow_nan=False).encode(),mtime=0))
 print('geometry-only',len(items),sum(t['covered']for t in items),CRIT)
if __name__=='__main__':run()
