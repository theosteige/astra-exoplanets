"""Outer-clock stress tests for the two other alias-sensitive peaks.

Only timing clocks with leverage over the disputed orbit are included. These
are local dynamic fits. Other planets and stellar blends remain unmodeled.
"""
from prediction_capacity import *
def dataset(d,m,num,mode):
 # Set physically indicative known transiter masses only to challenge aliases.
 if num==1422:
  known={1422.05:3.,1422.04:4.};ms=.498
 elif num==3444:
  known={3444.02:10.};ms=.507
 else:raise ValueError(num)
 zz=[];v=m[m.num==num]
 for koi in known:
  q=d[d.KOI.eq(koi)]
  if mode!='all':q=q[q.Over.eq(0)]
  if mode=='clean':q=q[q.Out.eq(0)&q['f_O-C'].isna()]
  if mode=='quality':q=q[(q.Out.astype(int)&57)==0]
  if mode.startswith('delete'):q=q[q.N.ne(int(mode[6:]))]
  o=obs(q);o.tobs=o.t+q['O-C'].to_numpy()/1440
  o.noise=o.e*max(1.,mad(np.diff(o.r/o.e))/np.sqrt(2))**.6;o.expected=o.t0+o.p*o.k
  zz.append(o)
 return ns(zz=zz,ms=ms,w=v,mode=mode,ml=list(known.values()))
def dyn(s,x,step=25,stop=1108.):
 bodies=[];L=2*len(s.zz)
 for j,o in enumerate(s.zz):
  p=o.p*(1+x[2*j+1]/(500*1440))
  t0=o.t0+(x[2*j]+x[2*j+1]*(o.t0-550)/500)/1440
  bodies.append((p,s.ml[j],0.,0.,(90.+360*(40.-t0)/p)%360.,j))
 if len(x)>L:
  px,phi,m,h,k=x[L:];w=np.degrees(np.arctan2(k,h))
  bodies.append((px,m,np.hypot(h,k),w,(90.+360*((40.-550)/px-phi)-w)%360.,-1))
 bodies.sort()
 z=ttvfast.ttvfast([ttvfast.models.Planet(mu*M0,p,e,90.,0.,w,M)for p,mu,e,w,M,j in bodies],s.ms,40.,bodies[0][0]/step,stop)['positions']
 try:n=z[2].index(-2.)
 except ValueError:n=next((i for i,t in enumerate(z[2])if t<=0.),len(z[2]))
 who=np.asarray(z[0][:n]); times=np.asarray(z[2][:n]);res=[];fore=[]
 for rank,body in enumerate(bodies):
  k=body[-1]
  y=times[who==rank]
  if k<0:
   fore=y[(y>=1090)&(y<=1525)]
   continue
  o=s.zz[k];dt=y[:,None]-o.expected[None,:]
  if not len(dt):return np.full(sum(o.n for o in s.zz),1e5),np.array([])
  p=y[np.argmin(abs(dt),axis=0)]
  if not np.isfinite(p).all()or np.max(abs(p-o.expected))>.12*o.p:return np.full(sum(o.n for o in s.zz),1e5),np.array([])
  res.append((o.tobs-p)*1440/o.noise)
 return np.concatenate(res),np.asarray(fore)
def perturb(s,start=None):
 L=2*len(s.zz)
 x0=[5.]*L;lo=[-1200.]*L;hi=[1200.]*L;sc=[20.]*L;step=[.02]*L
 if start:
  p,phase,mass,h,k=start
  x0+=list(start);lo+=[.982*p,phase-.24,.01,-.09,-.09];hi+=[1.018*p,phase+.24,35.,.09,.09]
  sc+=[.2,.02,2.,.01,.01];step+=[.00002,.000002,.001,.000002,.000002]
 def fit(x):
  z,_=dyn(s,x)
  return np.r_[z,x[L+3:]/.05]if start else z
 def jac(x):
  b=fit(x)
  return np.column_stack([(fit(x+t)-b)/v for t,v in zip(np.diag(step),step)])
 f=least_squares(fit,x0,jac=jac,x_scale=sc,bounds=(lo,hi),max_nfev=110,gtol=1e-6,xtol=1e-6,ftol=1e-6)
 x=f.x;cov=np.linalg.pinv(f.jac.T@f.jac)
 z,t=dyn(s,x,step=50,stop=1532.);n=len(z)
 out=dict(n=n,converged=bool(f.success),chi=float(z@z),penalty=float(f.fun@f.fun),evaluations=f.nfev,x=x.tolist(),forecast=t.tolist())
 if start:
  per,phase,mass,h,k=x[L:];e=np.hypot(h,k)
  base=per**(2./3.);a=np.array([o.p for o in s.zz])**(2./3.);hill=(a+base)/2*((mass+np.array(s.ml))*M0/3/s.ms)**(1./3.)
  clearance=float(np.min((abs(a-base)-base*e)/hill))
  covar=np.sqrt(np.maximum(0,np.diag(cov)))
  def der(x):
   _,y=dyn(s,x,step=50,stop=1532.)
   if not len(y):return np.zeros_like(t)
   return y[np.argmin(abs(y[:,None]-t[None,:]),axis=0)]
  B=np.column_stack([(der(x+u)-t)/v for u,v in zip(np.diag(step),step)])
  sigma=np.sqrt(np.maximum(0,np.diag(B@cov@B.T)))
  out.update(P=per,phase=phase,mass=mass,apparent_err=covar[L+2],e=e,clearance=clearance,perr=covar[L],sigma=sigma.tolist())
 return out
def run():
 d,m,_=data();out=[];st=time.monotonic()
 for num in [1422,3444]:
  seeds=[]
  for name in ['dynamics_base','dynamics_clean','eccentric']:
   row=pd.read_csv(name+'.csv').query('num==@num').iloc[0]
   w=np.deg2rad(row.get('omega',0));e=row.get('e',0.)
   seeds.append((row.Px,row.phase,row.Mfit,e*np.cos(w),e*np.sin(w)))
  for mode in ['base','clean','all']:
   s=dataset(d,m,num,mode);baseline=perturb(s)
   for g in seeds:
    u=perturb(s,g);u.update(num=num,mode=mode,start=g[0],known_chi=baseline['chi'],gain=baseline['chi']-u['chi'])
    out.append(u)
    print(round(time.monotonic()-st,1),num,mode,*(round(u[k],3)for k in ['start','P','mass','apparent_err','e','clearance','gain','known_chi']),u['converged'])
    save('minority.json',out)
if __name__=='__main__':run()
