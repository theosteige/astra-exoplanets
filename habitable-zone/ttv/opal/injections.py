"""Paired sign reversal in discovery only. Two geometric signals per sampled star."""
from detect import *
import filtering,os
from discovery import loaded
from design import rows
from sampling import plans
def model(t,u):
 # Circular sky chord. Quadratic limb darkening, 17 time nodes, 21 equal-area rings
 # by 36 azimuths over the *planet* disc. Discovery search uses a different trapezoid.
 p,e,d,b,a,r=[u[j]for j in ('P','E','d','b','a','rr')]
 dt=residual(t,p,e);out=np.zeros_like(dt);h=abs(dt)<.5*(d+LC)
 wt=.5;quad=.18
 x=dt[h,None]+((np.arange(17)+.5)/17-.5)*LC
 z=np.sqrt(b*b+(a*a-b*b)*np.sin(2.*np.pi*x/p)**2)
 r2=(r*np.sqrt((np.arange(21)+.5)/21.))[:,None]
 da=r2*np.cos(2.*np.pi*(np.arange(36)+.5)[None,:]/36)
 sq=z[:,:,None,None]**2+r2[None,None,:,:]**2+2*z[:,:,None,None]*da[None,None,:,:]
 mu=np.sqrt(np.maximum(0.,1.-sq));disk=(sq<=1.)*(1.-wt*(1.-mu)-quad*(1.-mu)**2)
 out[h]=r*r*disk.mean(axis=(1,2,3))/(1.-wt/3.-quad/6.)
 return out
def matches(u,trials,span):
 p,e,d=[u[j]for j in ('P','E','d')]
 alias=None;best=None
 for i,t in enumerate(trials):
  dyn=abs(t['P']/p-1.)*span/d
  phase=abs(float(residual(t['E'],p,e)))/d
  if dyn<1. and phase<1.:
   best=dict(rank=i+1,P=t['P'],phase=phase,drift=dyn,z=t['z'],loo=t['loo'],n=t['n']);break
  if alias is None:
   for scale in [.25,1/3,.5,2/3,1.5,2,3,4]:
    f=p*scale
    if abs(t['P']/f-1.)*span<d and abs(residual(t['E'],min(f,p),e))<d:
     alias=dict(rank=i+1,scale=scale,P=t['P'])
 return best,alias
def run(root):
 folder=root/'injected';folder.mkdir(exist_ok=True)
 a=allocation()[0];o=load(BASE/'injection_plan.json');assert o['sampling']==digest(BASE/'sampling.py')and o['plans']==plans()
 for n,h in o['detector'].items():assert digest(BASE/n)==h
 disk=root/'derived'
 for v in o['plans']:
  k=v['KIC'];dest=folder/f'{k}_{v["stratum"]:02d}.json'
  if dest.is_file():continue
  r=a[k]
  seq=[(z,t,s,p,model(t,v))for z,t,s,p in loaded(k,disk)]
  result=[]
  for sign in o['signs']:
   def synthetic(target,where):
    assert target==k and where==disk
    for z,t,s,p,d in seq:yield z,t,s,p-sign*d*np.median(p)
   assert filtering.loaded is loaded
   filtering.loaded=synthetic
   try:u=detect(r,disk=disk,rich=True)
   finally:filtering.loaded=loaded
   tag='dip'if sign>0 else'bright';w=u[tag];hit,alias=matches(v,w,u['span'])
   result.append(dict(sign=sign,hit=hit,alias=alias,leader=w[0]if w else None))
  y=dict(plan=digest(BASE/'injection_plan.json'),KIC=k,photometry=load(disk/f'{k}.json')['array_sha256'],results=result)
  atomic(dest,(json.dumps(y,indent=1,allow_nan=False)+'\n').encode())
  print(k,v['Rp'],round(v['nominal'],2),[v['hit']and v['hit']['rank']for v in result],flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:run(Path(os.environ.get('OPAL_ROOT',str(BASE))))
 else:raise ValueError(sys.argv)
