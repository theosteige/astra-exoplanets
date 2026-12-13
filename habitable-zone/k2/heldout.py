"""Test precommitted K2 predictions on their reserved campaigns, including off-phase contrasts."""
from joint import *
from scipy.signal import correlate
def pattern(grid,draws):
 # Build the predictive mean finite-cadence light loss in ppm on a regular fine grid.
 shape_ppm=np.zeros(len(grid));step=grid[1]-grid[0]
 for e,p,d,g,depth in draws:
  lo=math.ceil((grid[0]-e-.5*(d+CAD))/p);hi=math.floor((grid[-1]-e+.5*(d+CAD))/p)
  if hi<lo:continue
  centers=e+np.arange(lo,hi+1)*p
  h=math.ceil(.5*(d+CAD)/step)
  j=np.rint((centers-grid[0])/step).astype(int)
  ix=j[:,None]+np.arange(-h-1,h+2)[None,:]
  ok=(ix>=0)&(ix<len(grid));a=ix[ok]
  b=grid[a]-np.broadcast_to(centers[:,None],ix.shape)[ok]
  shape_ppm[a]+=depth*shape(b,d,g)/len(draws)
 return shape_ppm
def predtest(t,y,sig,draws,sg):
 # Compute the template-shift correlation at intervals of a fifth of an exposure.
 # Linear deposition of individual SFF times on that grid avoids integer cadence jumps.
 e,p,d,g,depth=np.median(draws,axis=0)
 half=max(31,math.ceil(.5*p/(CAD/5.)))
 step=.5*p/half
 z=(t-t[0])/step;i=np.floor(z).astype(int);b=z-i
 n=i[-1]+2
 def pack(v):return np.bincount(i,(1-b)*v,minlength=n)+np.bincount(i+1,b*v,minlength=n)
 a=pack(-sg*(y-y.mean())/sig)
 w=pack(np.ones(len(y)))
 tt=t[0]+(np.arange(n+2*half)-half)*step
 kernel=pattern(tt,draws)
 norm=correlate(kernel**2,w,mode='valid',method='fft')-correlate(kernel,w,mode='valid',method='fft')**2/w.sum()
 comp=correlate(kernel,a,mode='valid',method='fft')
 zscore=np.divide(comp,np.sqrt(norm.clip(1.e-16)),out=np.zeros_like(norm),where=norm>1.e-8)
 shifts=(half-np.arange(len(zscore)))*step
 # Exclude the posterior timing envelope when estimating the comparison distribution.
 rotation=round((np.median(t)-e)/p)
 mids=draws[:,0]+rotation*draws[:,1]
 guard=max(2.5*d,np.ptp(np.quantile(mids,[.005,.995]))+1.5*d)
 control=(abs(shifts)>guard)&(norm>.30*max(1.e-8,norm[half]))
 base=zscore[control]
 mu=np.median(base)if len(base)>20 else 0.
 scatter=max(1.,mad(base))if len(base)>20 else np.inf
 rms=norm[half]**.5 if norm[half]>1.e-8 else 0.
 stat=zscore[half] if rms else 0.
 z=(stat-mu)/scatter
 v=dict(z=float(stat),corrected=float(z),phase_rank=float((1+(base>=stat).sum())/(1+len(base))),
        opp_rank=float((1+(base<=stat).sum())/(1+len(base))),samples=len(base),phase_median=float(mu),
        phase_scale=float(scatter) if np.isfinite(scatter)else None,
        predicted_z=float(rms/sig),measured_depth=float(depth*sig*stat/rms)if rms else None,
        err=float(depth*sig*scatter/rms)if rms and np.isfinite(scatter)else None,
        n_cadences=int(len(t)),bkjd_min=float(t.min()),bkjd_max=float(t.max()),timing_sd_h=float(np.std(mids)*24),
        guard_d=float(guard))
 return v
def prediction(campaign,t,y,draws,sg):
 m=prep(t,y)
 if m is None:return dict(campaign=campaign,status='insufficient data')
 t,z,sig,rot=m
 center=np.median(draws,axis=0)
 out=dict(campaign=campaign,status='ok',sig=float(sig),rot=rot)
 out['predictive']=predtest(t,z,sig,draws,sg)
 out['median']=predtest(t,z,sig,center[None,:],sg)
 e,p,d,g,dep=center;visits=[]
 for j in range(math.ceil((min(t)-e-.5*d)/p),math.floor((max(t)-e+.5*d)/p)+1):
  c=e+j*p
  a=win(t,y,sig,c,d)
  if a:
   a.camp=campaign;a.j=j
   visits.append(diagnostics(a,e,p,d,g,sg))
 out['at_median']=visits
 return out
def validate(root,expected,download=False):
 f=root/'seal.json';digest=sha(f.read_bytes())
 if digest!=expected:raise ValueError('invalid seal')
 lock=json.loads(f.read_bytes())
 if lock['split_sha256']!=LOCK:raise ValueError('split does not agree')
 for p,h in lock['inputs'].items():
  if sha(Path(p).read_bytes())!=h:raise ValueError('frozen file has changed '+p)
 data=json.loads((root/'predictions.json').read_text())
 def verifier(epic,camp):
  return any(int(r['epic'])==epic and camp in r['test'] for r in data)and sha(f.read_bytes())==expected
 results=[]
 for trial in data:
  epic=trial['epic'];r=sample()[epic]
  x=np.loadtxt(root/trial['draws'],skiprows=1,delimiter=',')
  assert x.shape==(256,5)
  for camp in trial['test']:
   p,m=paths(epic,camp,'test')
   if not download and not(p.exists()and m.exists()):raise RuntimeError('supply --retrieve to obtain the precommitted campaign')
   b,meta=retrieve(epic,camp,'test',verifier=verifier)
   t,y=series(b);t,y=masked(r,t,y)
   v=prediction(camp,t,y,x,trial['sign'])
   v.update(epic=epic,label=trial['label'],source=meta,seal_sha256=expected)
   results.append(v)
   print(v['label'],camp,[(k,*[round(float(v[k][a]),4)for a in ['corrected','phase_rank','predicted_z']])for k in ['predictive','median']if k in v],flush=True)
 store=root/'results.json'
 write(store,(json.dumps(results,indent=2,allow_nan=False)+'\n').encode())
if __name__=='__main__':validate(Path(sys.argv[1]),sys.argv[2],download='--retrieve'in sys.argv[3:])
