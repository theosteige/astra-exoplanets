"""Power planning only. Inputs are discovery data and the already-registered public approximate calendar."""
from diagnostic import *
from design import save
from scipy.special import log_ndtr,ndtr,ndtri,logsumexp
from scipy.stats import norm
import functools
CAL={int(v['q']):(float(v['start']),float(v['end']))for v in rows(BASE/'calendar.csv')}
ALPHA=.01
FAMILY=192
TRIALS=2*FAMILY
CRIT=float(norm.isf(ALPHA/TRIALS))
HIGHLIGHT={'10454632_linear_dip_2','9872283_linear_bright_1'}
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
def rolling(k,data,u,rng,mapping,slots,nsim):
 # Translate a whole quarter by one random amount in a D quarter of the same roll.
 # Missing-day patterns and occasional spacecraft events are therefore correlated across its trial events.
 i0,z,w=mapping;sig=u['sign'];d=u['d']
 off={};m=len(slots);null=np.zeros((nsim,m));prec=np.zeros_like(null);jit=np.zeros_like(null)
 for j,slot in enumerate(slots):
  q=slot['q'];a,b=CAL[q]
  if q not in off:
   train=[v[0]['q']for v in data if v[0]['q']%4==q%4 and CAL[v[0]['q']][1]-CAL[v[0]['q']][0]>60.]
   if not train:train=[v[0]['q']for v in data if CAL[v[0]['q']][1]-CAL[v[0]['q']][0]>60.]
   assert not set(train)&{q}
   qs=rng.choice(train,nsim);x,y=np.array([CAL[q0]for q0 in qs]).T
   off[q]=(x,y,rng.random(nsim))
  x,y,t=off[q]
  c=x+((slot['epoch']-a+t*(y-x))%(y-x))
  p=np.floor(c/STEP+.5).astype(int)-i0;ix=np.clip(p,0,len(w)-1)
  alt=z[ix]*sig
  same=(p==ix)&(c>x+1.1*d)&(c<y-1.1*d)
  # D maps already include their gaps and known-planet cuts. Require geometric clearance in T separately.
  null[:,j]=np.where(same,alt,0.)
  prec[:,j]=np.where(same,w[ix],0.)
  jit[:,j]=rng.normal(size=nsim)
 return null,prec,jit
def simulate(key,r,data,u,mapping,seed):
 nsim=16384 if key in HIGHLIGHT else 3072;rng=np.random.default_rng(seed)
 ev,s,de,dp,depth,posterior=conditional(data,u,rng,nsim)
 qlist=possible(r,u,de,dp)
 usable=[x for x in qlist if x['eligible']]
 row=dict(key=key,KIC=int(r['KIC']),P=u['P'],E=u['E'],duration_h=24*u['d'],sign=u['sign'],D_z=s.get('nominal',0.),D_events=len(ev),calendar=len(qlist),clear=len(usable),distinct=len({x['q']for x in usable}),edge_mass=posterior['boundary'],draws=nsim)
 detail=dict(posterior=posterior,calendar=qlist)
 # Use one placeholder null slot for geometrically empty calendars. No weights or results assigned to it.
 if usable:
  null,w,jitter=rolling(row['KIC'],data,u,rng,mapping,usable,nsim)
  n=np.array([x['n']for x in usable]);q=np.array([x['q']for x in usable]);clock=de[:,None]+dp[:,None]*n[None,:]
 else:
  w=null=jitter=clock=np.zeros((nsim,1));q=np.array([-1])
 scale=np.sqrt(np.sum(w*w,axis=1));den=np.maximum(scale,1.e-10)
 supplied=np.maximum(0.,s.get('mean',0.));rho=autocorr(u['d'])
 qmask=np.stack([np.any(w[:,q==j]>0.,axis=1)for j in np.unique(q)],axis=1)
 usable_n=qmask.sum(axis=1)
 complete=usable_n>=2
 row.update(coverage2=float(complete.mean()),coverage3=float((usable_n>=3).mean()))
 znull=np.sum(null*w,axis=1)/den
 def consistent(term):
  qscore=np.stack([(term[:,q==j]*w[:,q==j]).sum(axis=1)for j in np.unique(q)],axis=1)
  peak=qscore.max(axis=1);total=qscore.sum(axis=1)
  return complete&(peak<.75*total)&(np.sum(qscore>0.,axis=1)>=2)
 row.update(null_crude=float(np.mean((znull>=CRIT)&consistent(null))),null_sd=float(np.std(znull[complete]))if complete.sum()>5 else 0.)
 scenarios={}
 for name,lag,amp,noise in [
  ('fixed',clock*0.,np.full(nsim,supplied),1.),
  ('clock',clock,np.full(nsim,supplied),1.),
  ('draw',clock,depth,1.),
  ('stress',clock+jitter/24.,.75*depth,1.25),
  ('wide',clock+2.*jitter/24.,.75*depth,1.25)]:
  attenuation=np.interp(lag,*rho,left=0.,right=0.)
  signal=amp[:,None]*attenuation*w/noise
  expected=(signal*w).sum(axis=1)/den
  z=znull+expected
  # Negative evidence under a no-signal draw against each paired fixed signal, not a marginal Bayes factor.
  loglr=expected*znull-.5*expected**2
  good=(z>=CRIT)&consistent(null+signal)
  odds=(loglr<=-math.log(10.))&complete
  metrics=dict(expectation=quantile(expected),probability=float(good.mean()),reject_noise10=float(odds.mean()),unconditional_above4=float((z>4.).mean()),unconditional_above5=float((z>5.).mean()),conditional_on_2=quantile(expected[complete])if complete.any()else[])
  row[name+'_z']=metrics['expectation'][2];row[name+'_power']=metrics['probability'];row[name+'_against']=metrics['reject_noise10']
  scenarios[name]=metrics
 detail['scenarios']=scenarios
 return row,detail
def run():
 table=allocation()[0];full=[];details={}
 for k,r in table.items():
  if not int(r['science']):continue
  v,data=discovery(k);memo={}
  for group in ['linear_dip','linear_bright']:
   assert len(v[group])==16
   for i,u in enumerate(v[group]):
    if u['d']not in memo:memo[u['d']]=maps(data,u['d'])
    name=f'{k}_{group}_{i}'
    row,detail=simulate(name,r,data,u,memo[u['d']],2026121400+len(full))
    full.append(row);details[name]=detail
    if name in HIGHLIGHT:print('Key',name,*[(a,round(float(b),4))for a,b in row.items()if a.endswith(('_z','_power','_against'))or a=='coverage2'],flush=True)
  for s in [1,-1]:
   sub=[x for x in full if x['KIC']==k and x['sign']==s]
   pick=max(sub,key=lambda x:x['draw_power'])
   print(k,s,'Best planning power',pick['key'],round(pick['P'],5),round(pick['draw_z'],3),round(pick['draw_power'],3),round(pick['stress_power'],3),flush=True)
 assert len(full)==FAMILY
 print('Family',len(full),'two-sided trials',TRIALS,'critical normal score',CRIT,'eligible geometry',sum(x['distinct']>=2 for x in full),'high power >.25',sum(x['draw_power']>.25 for x in full))
 save(BASE/'planning.csv',full)
 val=dict(proposals=FAMILY,sign_trials=TRIALS,normal_cut=CRIT,details=details)
 (BASE/'planning.json.gz').write_bytes(gzip.compress(json.dumps(val,allow_nan=False,indent=1).encode(),mtime=0))
if __name__=='__main__':run()
