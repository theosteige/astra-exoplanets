"""Feasibility only. Conditional clocks fit solely to the already assigned Kepler D data.

This module is separate from the registered discovery gate. It cannot promote a failed trial.
Local priors condition on a selected peak. Power is illustrative and cannot validate a signal.
"""
from evidence import *
import family
from scipy.special import log_ndtr,ndtr,ndtri,logsumexp
from scipy.stats import qmc,norm
import hashlib,functools
CAL={int(t['q']):(float(t['start']),float(t['end']))for t in rows(BASE/'calendar.csv')}
def quantile(v):return [float(t)for t in np.quantile(v,[.025,.16,.50,.84,.975])]
def mix(u,S):
 # Five clock coordinates. Rates span ±0.45 cycles on the observed D baseline.
 # A common duration is intentionally fixed in this diagnostic.
 rr=2.*S-1.;d=u['d'];p=u['P'];L=u['span']
 e=u['E']+rr[:,0]*.55*d;period=p+rr[:,1]*1.20*d*p/L
 if not u['k']:
  return np.column_stack([period,e,np.zeros((len(S),3))])
 f=L/u['inner']+.45*rr[:,4]
 a=u['A']+.45*d*rr[:,2];b=u['B']+.45*d*rr[:,3]
 valid=(f>=.64)&(f<=5.85)&(f*period<=.25*L)&(np.hypot(a,b)<=np.minimum(.012*period,1.05*d))
 return np.column_stack([period,e,a,b,f/L])[valid]
def predicted(trials,n):
 p,e,a,b,f=trials[:,:5].T
 return e+p*n+a*np.sin(2.*np.pi*n*p*f)+b*np.cos(2.*np.pi*n*p*f)
def uncertainty(d,u,key,pow2=14):
 seed=int(hashlib.sha256(key.encode()).hexdigest()[:8],16);rng=np.random.default_rng(seed)
 ev,q=safe(d,u);assert len(ev)>=3
 data={m['q']:(t,y,sd) for m,t,y,_,sd,*_ in d}
 dur=u['d'];sg=u['sign']
 # Use every D event with a valid registered local fit, keeping its sample windows fixed.
 samples=mix(u,qmc.Sobol(d=5,scramble=True,seed=seed).random_base2(pow2))
 samples=np.vstack([[u['P'],u['E'],u['A'],u['B'],1./u['inner'] if u['k'] else 0.],samples]);n=len(samples)
 total=np.zeros(n);info=np.zeros(n)
 grid=np.linspace(-2.,2.,135)*dur
 for v in ev:
  t,y,sd=data[v['q']];dx=t-v['t'];use=abs(dx)<max(3.55*dur,8.*LC)
  dx=dx[use];dy=y[use]*sg
  X=np.column_stack([np.ones(len(dx)),dx/dur,(dx/dur)**2])
  pulse=shape(dx[:,None]-grid[None,:],dur)
  pulse-=X@np.linalg.lstsq(X,pulse,rcond=None)[0]
  signal=pulse.T@dy;precision=(pulse**2).sum(axis=0)
  scale=max(sd,v['error']*np.sqrt(precision[len(grid)//2]))*1.15
  delt=predicted(samples,v['n'])-v['t']
  total+=np.interp(delt,grid,signal)/scale**2
  info+=np.interp(delt,grid,precision)/scale**2
  info[abs(delt)>2.*dur]=np.nan
 # Half-normal weak depth prior in ppm. The likelihood temperature is conservative.
 info+=1./1500.**2
 z=total/np.sqrt(info);lw=.5*z*z+log_ndtr(z)-.5*np.log(info)
 lw[~np.isfinite(lw)]=-np.inf;w=np.exp(lw-logsumexp(lw))
 index=rng.choice(n,2048,p=w)
 x=z[index];f=ndtr(-x);depth=(x+ndtri(np.minimum(.99999999999,f+rng.random(len(f))*(1-f))))/np.sqrt(info[index])
 out=np.column_stack([samples[index],depth])
 desc=dict(drawn=n,effective=1./float(w@w),depth=quantile(depth),P=quantile(out[:,0]),E=quantile(out[:,1]),amplitude=quantile(np.hypot(out[:,2],out[:,3])) )
 return out,desc,ev,q
@functools.lru_cache(None)
def attenuation(d):
 t=np.linspace(-3.2,3.2,215)*d
 x=np.column_stack([np.ones_like(t),t/d,(t/d)**2])
 u=shape(t,d);u-=x@np.linalg.lstsq(x,u,rcond=None)[0]
 shift=np.linspace(-3.7,3.7,201)*d
 return shift,shape(t[:,None]-shift[None,:],d).T@u/(u@u)
def windows(r,u,post):
 w=[];matrix=[]
 for q in map(int,r['test'].split()):
  a,b=CAL[q]
  for e in centers(u,a,b):
   n=int(round((e-u['E'])/u['P']));offset=predicted(post,n)-e
   margin=min(e-a,b-e)
   active=margin>1.20*u['d']
   w.append(dict(q=q,n=n,center=float(e),delta_h=quantile(offset*24.),eligible=bool(active),margin=float(margin)))
   if active:matrix.append(offset)
 return w,np.array(matrix).T
def estimate(r,u,post,ev,key):
 slots,dt=windows(r,u,post);active=[v for v in slots if v['eligible']];n=len(active);d=u['d']
 if n<2:return dict(events=n,slots=slots)
 seed=int(hashlib.sha256((key+'proj').encode()).hexdigest()[:8],16);rng=np.random.default_rng(seed)
 sd=np.array([v['error']for v in ev])
 # Compare a fixed linear matched filter with period-uncertainty projection. No H flux.
 sh,rho=attenuation(d);dil=np.interp(dt,sh,rho,left=0.,right=0.)
 proxy=rng.choice(sd,size=dt.shape);visible=(rng.random(dt.shape)<.82)
 groups=np.array([x['q']for x in active]);ok=np.asarray([np.unique(groups[row]).size>=2 and row.sum()>=2 for row in visible])
 iv=visible/proxy**2;w=np.sqrt(np.maximum(1.e-30,iv.sum(axis=1)))
 fixed=post[:,5]*(iv*dil).sum(axis=1)/w
 ideal=post[:,5]*w
 critical=family.critical(family.census(BASE))
 return dict(events=n,quarters=len(set(groups)),slots=slots,coverage=float(ok.mean()),atten=float(np.mean(dil)),fixed=quantile(fixed),ideal=quantile(ideal),power=float(np.mean(ndtr(fixed-critical)*ok)),half=float(np.mean(ndtr(.5*fixed-critical)*ok)),critical=critical)
def run(root):
 meta=allocation()[0];items=[];offsets={}
 for target in rows(root/'evidence_stress.csv'):
  k=int(target['KIC']);key=target['key'];s=load(root/f'scan/{k}.json')
  assert int(meta[k]['science'])and s['allocation']==H
  u=dict(s[target['group']][int(target['idx'])],span=s['span'])
  d=prepare(k,root/'derived')
  post,desc,ev,res=uncertainty(d,u,key,pow2=15 if target['gate']=='True'else 13)
  calc=estimate(meta[k],u,post,ev,key)
  items.append(dict(key=key,clock=u,previous_gate=target['gate'],depth=desc['depth'],local=desc,simulation=calc))
  if target['gate']=='True':offsets[key]=post
 (root/'local_clocks.json').write_text(json.dumps(dict(disclosure='Local feasibility from D only, fixed duration and conditional on selected peak. No formal inference or authority to inspect H.',clocks=items),allow_nan=False,indent=1)+'\n')
 np.savez_compressed(root/'shift_forecasts.npz',**offsets)
 print('Local projection',len(items),'stress survivors',len(offsets))
 for x in items:
  if x['previous_gate']=='True':print(x['key'],x['simulation'].get('power'),round(x['local']['effective'],1))
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
