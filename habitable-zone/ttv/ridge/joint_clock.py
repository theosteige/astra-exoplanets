"""Discovery-only joint timing, shape and depth posterior within each selected mode."""
from robust import *
from cal import dates
from scipy.special import ndtr,ndtri,logsumexp
from scipy.stats import qmc
def choices():
 return [(2,0),(26,2),(75,0),(127,8),(143,2),(195,5),(195,4)]
def select(rank,index):
 st=permitted()[1][rank-1];g=st['source_id'];assert int(st['rank'])==rank
 z=loadgz(D/'searches'/(g+'.json.gz'))['fits']
 positive=next(r for r in z if r['index']==index and r['sign']==1)
 f=float(st['p_venus']);h=float(st['p_mars'])
 reverse=[x for x in z if x['sign']==-1 and f<=x['period']<=h and x['n']>=3]
 assert reverse
 neg=max(reverse,key=lambda x:(evaluate(st,x)['flags']=='-',evaluate(st,x)['merit']))
 return st,positive,neg
def mode(st,z):
 # Reuse only the discovery window definitions. Discard external-camera flags
 # independent of the target's signed event amplitude. All retained events share
 # a single period, epoch and integration-aware trapezoid.
 g=st['source_id'];rank=int(st['rank'])
 cs=curves(st,D/'discovery');raw=s.data_for(cs)
 p=z['period'];ep=z['epoch'];d=z['dur'];sign=z['sign']
 w=s.window(raw,ep,p,d,sign);excluded=[]
 item=next((r for r in loadgz(D/'local'/(g+'.json.gz'))if r['index']==z['index']),None)
 if item is not None:
  for e,v in zip(z['events'],item['inquiry']):
   if v['blocked']:excluded.append((int(e[0]),int(e[1])))
 keep=np.ones(len(w.labels),dtype=bool)
 for j,(sec,k,when,n,q)in enumerate(w.labels):
  if (sec,k)in excluded:keep[j]=False;w.coef[j,2]=0.
 # Do not condition a reverse control on its disappearing in the veto screen.
 # If fewer than three events remain, record the full control unmasked.
 unmasked=False
 if sum(keep)<3:w=s.window(raw,ep,p,d,sign);unmasked=True
 robust=next((v for v in loadgz(D/'robust.json.gz')if v['rank']==rank and v['index']==z['index']),None)
 scale=robust['details']['null']['scale'] if robust else max(z['scale'],1.)
 # Priors uniform in phase and end-to-end drift, bounded within this discovery
 # mode. Durations concentrated near a random impact-parameter expectation.
 central=.0756*24.*float(st['rad'])*(p/float(st['mass']))**(1/3)
 dlist=central*np.array([.47,.57,.67,.77,.87,.97,1.07,1.17,1.27])
 ilist=np.array([.06,.13,.24,.375])
 pw=np.array([.03,.04,.065,.09,.16,.27,.21,.09,.045]);iw=np.array([.22,.36,.29,.13])
 shift=np.linspace(-.65,.65,45)*d;drift=np.linspace(-1.05,1.05,85)*d
 de,dp,dd,dg=np.meshgrid(shift,drift,dlist,ilist,indexing='ij')
 trial=np.column_stack([ax.ravel()for ax in (de,dp,dd,dg)])
 a,b=s.calc(w,trial).T/scale**2
 if not np.all(b>0):raise ValueError((rank,z['index'],'no weight'))
 sig=1./np.sqrt(b);mu=a/b;score=a*sig
 max_depth=max(.035,3.*z['depth'])
 low=ndtr(-score);high=ndtr((max_depth-mu)/sig)
 # Positive depth marginalized analytically, with a common broad flat prior.
 lp=.5*score**2+np.log(sig*np.maximum(high-low,1.e-270)/max_depth)
 shape=de.shape
 lp=lp.reshape(shape)+np.log(pw[None,None,:,None]*iw[None,None,None,:])
 weights=np.exp(lp-logsumexp(lp));assert abs(weights.sum()-1.)<1.e-7
 samples=qmc.Sobol(2,scramble=True,seed=rank*3+8+sign).random_base2(m=10)
 cdf=np.cumsum(weights.ravel());ix=np.searchsorted(cdf,samples[:,0]*cdf[-1])
 de0,dp0,dd0,dg0=trial[ix].T
 draw_depth=mu[ix]+sig[ix]*ndtri(np.clip(low[ix]+samples[:,1]*(high[ix]-low[ix]),1.e-15,1.-1.e-15))
 periods=p+dp0/(24*w.span);epochs=ep+de0/24.-w.mid*dp0/(24*w.span)
 draws=np.column_stack([periods,epochs,dd0,dg0,draw_depth])
 draws=draws[np.argsort(periods,kind='stable')]
 mass=weights.sum(axis=(2,3));edge=1.-mass[2:-2,2:-2].sum()
 delta=lambda x:np.quantile(x,[.025,.16,.5,.84,.975]).tolist()
 result=dict(rank=rank,tic=st['tic'],source_id=g,index=z['index'],sign=sign,period=p,epoch=ep,dur=d,ing=z['ing'],depth=z['depth'],s=vfloat(scale),n=z['n'],excluded=excluded,unmasked=unmasked,period_minutes=delta((periods-p)*1440),epoch_minutes=delta((epochs-ep)*1440),dur_h=delta(dd0),planet_r=delta(float(st['rad'])*np.sqrt(draw_depth)/.0091577),depth_ppm=delta(draw_depth*1.e6),edge=edge,peak=float(score.max()),meanloglike=float(logsumexp(lp)-np.log(len(shift)*len(drift))),shape_likelihood=weights.sum(axis=(0,1)).tolist(),draws=draws.tolist())
 result['noise1h_median_ppm']=float(np.median([u.sig*np.sqrt(24.*u.dt)*1.e6 for u in cs]))
 result['noise1h_fast_ppm']=float(np.median([u.sig*np.sqrt(24.*u.dt)*1.e6 for u in cs if u.sec>=27]))
 visits=[int(u['sec'])for u in table(D/'roles.csv.gz')if int(u['rank'])==rank and u['role']=='reserve'];cal=dates()
 result['events']=[]
 for sec in visits:
  lo,hi=cal[sec];n0=math.floor((lo-ep)/p)+1;n1=math.floor((hi-ep)/p)
  if n1<n0:continue
  for k in range(n0,n1+1):
   delta_h=(epochs-ep+(periods-p)*k)*24.
   result['events'].append(dict(sec=sec,k=k,time=ep+k*p,shift_h=delta(delta_h),p33=float(np.mean(abs(delta_h)<=d/3))))
 return result
def vfloat(x):return float(x)
def construct():
 out=[];seen=set()
 for rank,k in choices():
  st,z,u=select(rank,k)
  for t in [z,u]:
   tag=(rank,t['index'])
   if tag in seen:continue
   seen.add(tag);r=mode(st,t);out.append(r)
   print(rank,t['index'],t['sign'],round(t['period'],6),'n',len(r['events']),'pm',np.round(r['period_minutes'][1:4],3),'eh',np.round(r['events'][-1]['shift_h'][1:4],3)if r['events']else None,'edge',round(r['edge'],3),'Rp',np.round(r['planet_r'][1:4],2),'sig1h',round(r['noise1h_fast_ppm']),flush=True)
 return out
if __name__=='__main__':
 rows=construct();savegz(D/'posterior.json.gz',rows)
