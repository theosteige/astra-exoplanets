"""Clock-level, training-only local profiles and repeatability against rotation. Descriptive diagnostics."""
from follow import *
from clock import input_rows
from design import save
def weighted(x,y):
 w=1./np.maximum(1.,np.asarray(y))**2
 if len(w)==0:return None
 a=float(np.sum(w*x)/np.sum(w));b=float(np.sum(w)**(-.5))
 return [int(len(w)),a,b,a/b]
def cutouts(data,u):
 main=observations(data,u)
 d=u['d'];sign=u['sign'];cut=[];indices=[]
 for z,t,y,s,sd,*_ in data:
  positions=[e for e in main if e['q']==z['q']]
  ds=np.diff(t)<1.09*LC
  for e in positions:
   x=(t-e['t'])/d;ok=abs(x)<3.75
   raw=np.stack([y[ok],s[ok]],axis=-1)*sign
   sigma=np.array([sd,max(3.,mad(np.diff(s)[ds])/math.sqrt(2))])
   x=x[ok];oot=abs(x)>.68
   if min(sum(x<-.68),sum(x>.68))<3 or sum(abs(x)<.5)<3:continue
   X=np.stack([np.ones_like(x),x,x*x],axis=1);mask=oot.copy()
   for j in range(2):
    if mask.sum()<6:break
    beta=np.linalg.lstsq(X[mask],raw[mask],rcond=None)[0];res=raw-X@beta
    scatter=np.maximum(sigma,[mad(w)for w in res[mask].T])
    if j==0:mask=oot&np.all(abs(res)<4.5*scatter,axis=1)
   if mask.sum()<6:continue
   W=1./scatter**2
   p=np.zeros((14,2));w=np.zeros_like(p)
   for ix in range(-7,7):
    used=(x>=ix/5.)&(x<(ix+1)/5.)
    if not used.any():continue
    p[ix+7]=np.sum(res[used],axis=0)*W
    w[ix+7]=W*np.sum(used)
   cut.append([p,w]);indices.append([e['q'],e['n']])
 if not cut:return dict(indices=[])
 p,w=np.sum(cut,axis=0);signal=p/np.maximum(w,1.e-20);sigma=np.maximum(w,1.e-20)**(-.5)
 def comb(s,a,b):
  h=w[a:b,s].sum();N=p[a:b,s].sum()
  if h<=0:return [None,None]
  return [float(N/h),float(h**-.5)]
 channels=[]
 for channel in [0,1]:
  mid=comb(channel,5,9);left=comb(channel,5,7);right=comb(channel,7,9)
  channels.append(dict(core=mid,left=left,right=right,asym=(left[0]-right[0])/math.hypot(left[1],right[1])if left[0]is not None and right[0]is not None else None))
 return dict(indices=indices,midphase=[(a+.5)/5. for a in range(-7,7)],mean=signal.tolist(),white_noise_sigma=sigma.tolist(),channels=channels)
def translated(data,u,offsets):
 # Do not reuse nominal transits or near-duplicates of the same nominal phase.
 d=u['d'];true=centers(u);seen=[];items=[]
 for dx in offsets:
  temp=observations(data,dict(u,E=u['E']+dx))
  for v in temp:
   if any(abs(v['t']-t)<1.48*d for t in true)or any(abs(v['t']-t)<1.25*d for t in seen):continue
   seen.append(v['t']);items.append(v)
 return dict(shift_days=offsets,n=len(items),PDC=weighted([v['depth']for v in items],[v['error']for v in items]),SAP=weighted([v['sap']for v in items],[v['se']for v in items]))
def run(root):
 item=load(root/'follow.json');models=load(root/'model.json');detail={};summary=[]
 for key,k,u,skip in input_rows(root):
  data=prepare(k,root/'derived',unmask=skip)
  rot=item['rotation'].get(str(k))
  if rot is None:rot=light(prepare(k,root/'derived'))
  offsets=[-1,1,-2,2]
  shifted=[translated(data,u,[f*v['period']for f in offsets])for v in rot['peaks'][:3]]
  flank=translated(data,u,[-2.*u['d'],2.*u['d']])
  profile=cutouts(data,u)
  m=measure(observations(data,u))
  c=models[str(k)]['berger'];p=u['P'];r=c[3]*(1.+math.sqrt(max(0.,m['mean']*1.e-6)))
  a=(c[4]*(p/365.25)**2)**(1./3.);limit=24.*p/math.pi*math.asin(.00465047*r/a)
  ratio=u['d']*24./limit
  detail[key]=dict(profile=profile,rotation=rot,translated=shifted,flank=flank,center=m)
  get=lambda xx:xx['PDC'][3]if xx['PDC']else None
  h=profile.get('channels',[{},{}])
  out=dict(key=key,sign=u['sign'],n=m['events'],n_positive=m['positive'],z=m['nominal'],rms=rot['amp'],nominal_rotation=rot['peaks'][0]['period'],amplitude_h=24.*math.hypot(u['A'],u['B']),ingress_asym=h[0].get('asym'),SAP_asym=h[1].get('asym'),side_z=get(flank),rot1=get(shifted[0]),rot2=get(shifted[1]),rot3=get(shifted[2]),duration_h=u['d']*24.,central_limit_h=limit,minimum_e=max(0.,(ratio**2-1.)/(ratio**2+1.)))
  summary.append(out)
  print(key,'events',out['n_positive'],'/',out['n'],*[round(out[z],3)if out[z]is not None else None for z in ['ingress_asym','side_z','rot1','rot2','rot3','minimum_e']],flush=True)
 save(root/'activity_guard.csv',summary)
 (root/'activity_guard.json.gz').write_bytes(gzip.compress(json.dumps(detail,allow_nan=False,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':run(BASE)
