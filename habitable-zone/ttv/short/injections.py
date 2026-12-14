"""Paired sign reversal in discovery only. Two geometric signals per sampled star."""
from detect import *
import filtering,os
from discovery import loaded
from design import rows
def unit(*args):return int(sha(repr(('Short Q 2026 pair v1',*args)).encode())[:13],16)/16**13
def plans():
 r=sorted((v for v in allocation()[0].values()if v['KIC']!='5868793'),key=lambda v:float(v['pred16_train']))
 out=[]
 # One of each radius per octile of nominal S/N, both signs on each same phase.
 for block in range(8):
  for j,rad in enumerate([1.,1.6,2.4]):
   n=int((block*3+(j+block)%3+.5)*len(r)/24.)
   v=r[n];k=int(v['KIC']);R=float(v['R']);M=float(v['M'])
   p=float(v['P'])*(1.04+1.08*unit(k,'p'));e=800.+p*(unit(k,'e')-.5)
   b=.08+.73*unit(k,'impact');a=(M*(p/365.256)**2)**(1/3)/(.00465047*R)
   rr=.0091577*rad/R
   width=float(p/np.pi*np.arcsin(np.sqrt(((1.+rr)**2-b*b)/(a*a-b*b))))
   nominal=float(v['pred16_train'])*(rad/1.6)**2*(float(v['testp'])/p)**.4
   out.append(dict(KIC=k,stratum=block,Rp=rad,rr=rr,P=p,E=e,b=b,a=a,d=width,nominal=nominal))
 assert len(out)==len(set(x['KIC']for x in out))==24
 return out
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
def commit():
 o=dict(allocation=H,script=digest(Path(__file__)),detector={p:digest(BASE/p)for p in ['discovery.py','filtering.py','detect.py','pairs.c']},signs=[1,-1],description='24 discovery slices paired at identical phase. Positive number is a dimming. Diagnostic only. One radius per nominal S/N octile. All misses and aliases retained.',plans=plans())
 p=BASE/'injection_plan.json';atomic(p,(json.dumps(o,indent=1)+'\n').encode());print('Internal sensitivity protocol',digest(p))
def run(root):
 folder=root/'injected';folder.mkdir(exist_ok=True)
 a=allocation()[0];o=load(BASE/'injection_plan.json');assert o['script']==digest(Path(__file__))and o['plans']==plans()
 for n,h in o['detector'].items():assert digest(BASE/n)==h
 disk=root/'derived'
 for v in o['plans']:
  k=v['KIC'];dest=folder/f'{k}.json'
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
 if sys.argv[1:]==['commit']:commit()
 elif len(sys.argv)==1:run(Path(os.environ.get('SHORT_ROOT',str(BASE))))
 else:raise ValueError(sys.argv)
