"""Numerical integration checks and event stress tests for preliminary peaks."""
from dynamical import *
from scipy.stats import norm
def profile(s,t):
 y=s.W@s.y
 x=s.W@t
 radius=np.linalg.norm(x)
 z=(x@y)/radius if radius else np.nan
 mass=z/radius
 gain=np.clip(mass,0,10)*(2*z*radius-np.clip(mass,0,10)*radius**2)
 return dict(z=z,linear_mass=mass,gain=gain,r1=radius)
def delta(s,t):
 y=s.W@s.y
 x=s.W@t
 return 2*y@x-x@x
def replay(num,pred,s,q,w):
 px=float(pred.Px);phase=float(pred.phase);z=template(s.zz,s.ms,px,phase)
 fit=profile(s,z);mass=np.clip(fit['linear_mass'],0.05,10)
 alt=[]
 for steps in [21,42,85,170]:
  t=template(s.zz,s.ms,px,phase,steps=steps)
  exact=template(s.zz,s.ms,px,phase,steps=steps,mass=mass)
  if t is None or exact is None:continue
  stats=profile(s,t)
  alt.append(dict(steps=steps,unit_delta=np.linalg.norm(s.W@(t-z)),max_abs_unit=np.max(abs(s.W@t)),exact_gain=delta(s,exact),nonlinear_change=np.linalg.norm(s.W@(exact-t*mass)),**stats))
 shifts=[]
 for mode in ['base','clean','all']:
  for k in [None,0,1,2,3]:
   valid=(np.floor((q.tn-45)/265)!=k)if k is not None else np.ones(len(q),bool)
   ss=scope(clocks(q[valid],w,mode=mode),w)
   if not ss: continue
   t=template(ss.zz,ss.ms,px,phase,steps=42)
   if t is None:continue
   shifts.append(dict(mode=mode,deleted=k,n=len(ss.y),**profile(ss,t)))
 return dict(fit=fit,integration=alt,variants=shifts)
def extreme(s,x,y):
 h=gridtest(s,x,y)
 i=np.argmax(h.strength);px,phi=h.grid[i];allh=[]
 for steps in (21,42,85,170):
  t=template(s.zz,s.ms,px,phi,steps=steps)
  un=template(s.zz,s.ms,px,phi,steps=steps,mass=1.e-5)
  if t is not None:allh.append(dict(steps=steps,max_dt=np.max(abs(t)),norm=np.linalg.norm(s.W@t),min_mass_norm=np.linalg.norm(s.W@un) if un is not None else None))
 return dict(px=px,phi=phi,extreme=allh)
def run():
 d,m,a=data()
 tests=[]
 for num in [2529,1422,3444,1596]:
  w=m[m.num==num];q=d[d.KOI.isin(w.KOI)]
  for stage in ['base','clean']:
   f=pd.read_csv('dynamics_'+stage+'.csv');tmp=f[f.num==num];s=scope(clocks(q,w,mode=stage),w)
   if not len(tmp)or not s:continue
   row=tmp.iloc[0]
   obj=replay(num,row,s,q,w)
   if stage=='base':obj.update(extreme(s,row.low,row.high))
   tests.append(dict(num=int(num),stage=stage,px0=float(row.Px),**obj))
   print(num,stage,[(z['steps'],round(z['z'],3),round(z['exact_gain'],2),round(z['nonlinear_change'],3)) for z in obj['integration']],[(z['mode'],z['n'],round(z['z'],2))for z in obj['variants']if z['deleted']is None])
   if stage=='base':print('largest response',round(obj['px'],3),[(z['steps'],round(z['norm'],3),round(z['min_mass_norm'],4))for z in obj['extreme']])
 save('stress.json',tests)
if __name__=='__main__':run()
