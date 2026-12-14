"""Dynamical falsification of the strongest one-clock result, Kepler-436.

Use the actual high-noise inner clock as well as the outer clock. Profile
ephemerides as direct time offsets, keeping TTVFast's osculating elements
and conjunction angles internally consistent at the same start time.
"""
from dynamical import *
from scipy.optimize import least_squares
from scipy.linalg import solve_triangular
def prepare(mode='base'):
 d,m,_=data()
 v=m[m.num==2529];q=d[d.KOI.isin(v.KOI)].copy()
 if mode!='all':q=q[q.Over==0]
 if mode=='clean':q=q[(q.Out==0)&(q['f_O-C'].isna())]
 if mode=='quality':q=q[(q.Out.astype(int)&57)==0]
 clocks=[obs(x) for k,x in q.groupby('KOI')]
 for o in clocks:
  o.tobs=o.t+q[q.KOI==o.ko]['O-C'].to_numpy()/1440
  o.noise=o.e*max(1.,mad(np.diff(o.r/o.e))/np.sqrt(2))**.6
  o.expected=o.t0+o.p*o.k
 return ns(q=q,zz=clocks,w=v,ms=float(v.M.iloc[0]),mode=mode,ml=[5.,8.])
def integrate(s,x,depth=25,stop=1108.):
 # Epoch shift and period drift (minutes of timing displacement per 500 d).
 bodies=[]
 for j,o in enumerate(s.zz):
  peri=o.p*(1+x[2*j+1]/(500*1440))
  center=o.t0+(x[j*2]+x[j*2+1]*(o.t0-550)/500)/1440.
  ma=(90+360*(40.-center)/peri)%360.
  bodies.append((peri,s.ml[j],0.,0.,ma,j))
 if len(x)>4:
  px,phase,mass,h,k=map(float,x[4:9])
  w=np.degrees(np.arctan2(k,h))
  ma=(90+360*((40.-550)/px-phase)-w)%360.
  bodies.append((px,mass,np.hypot(h,k),w,ma,-1))
 bodies.sort()
 raw=ttvfast.ttvfast([ttvfast.models.Planet(mu*M0,p,e,90.,0.,w,ma)for p,mu,e,w,ma,j in bodies],s.ms,40.,bodies[0][0]/depth,stop)['positions']
 try:n=raw[2].index(-2.)
 except ValueError:n=next((i for i,tm in enumerate(raw[2])if tm<=0.),len(raw[2]))
 ids=np.asarray(raw[0][:n]);tm=np.asarray(raw[2][:n])
 out=[]
 for j,o in enumerate(s.zz):
  jj=next(i for i,b in enumerate(bodies)if b[-1]==j)
  v=tm[ids==jj]
  if not len(v):return None
  r=np.searchsorted(v,o.expected)
  lo=(r-1).clip(0,len(v)-1);hi=r.clip(0,len(v)-1)
  t=v[np.where(abs(v[lo]-o.expected)<abs(v[hi]-o.expected),lo,hi)]
  if not np.isfinite(t).all()or np.max(abs(t-o.expected))>.16*o.p:return None
  out.append((o.tobs-t)*1440/o.noise)
 return out
def evaluate(s,x):
 rs=integrate(s,x)
 if rs is None:res=np.full(sum(o.n for o in s.zz),1e4)
 else:res=np.concatenate(rs)
 if len(x)>4:res=np.r_[res,x[7:9]/.05]
 return res
def model(s,px=None,phi=None,m0=5.,h0=0.,k0=0.,limit=50.,n=64,maxdiff=.022):
 low=[-800.,-800.]*2;hi=[800.,800.]*2;guess=[-7.,-7.,38.,38.];sc=[20.,25.]*2
 if px is not None:
  guess+=[px,phi,m0,h0,k0];sc+=[.1,.03,2.,.01,.01]
  low+=[px*(1-maxdiff),phi-.28,.01,-.105,-.105]
  hi+=[px*(1+maxdiff),phi+.28,limit,.105,.105]
 def jac(x):
  # Default machine-epsilon ephemeris steps compete with integrator precision.
  # Use fixed, resolved directional steps in the physical parameter units.
  z=evaluate(s,x);df=np.array([.02,.02,.02,.02,.00002,.000002,.001,.000002,.000002])[:len(x)]
  return np.column_stack([(evaluate(s,x+d)-z)/delta for d,delta in zip(np.diag(df),df)])
 fit=least_squares(lambda x:evaluate(s,x),guess,jac=jac,x_scale=sc,bounds=(low,hi),max_nfev=n,ftol=2e-7,xtol=1e-7,gtol=1e-6)
 x=fit.x;vf=integrate(s,x,50)
 cs=[float(v@v) for v in vf];err=np.sqrt(np.diag(np.linalg.pinv(fit.jac.T@fit.jac)))
 d=dict(mode=s.mode,init=px,phase0=phi,evals=fit.nfev,converged=bool(fit.success),chi1=cs[0],chi2=cs[1],chi=sum(cs),penalty=float(fit.fun@fit.fun),xo=x.tolist(),known_mass=s.ml)
 if px is not None:d.update(P=x[4],phase=x[5],mass=x[6],ecc=np.hypot(x[7],x[8]),perr_formal=err[4],merr_formal=err[6],h=x[7],k=x[8])
 return d
def run():
 st=time.monotonic();out=[]
 seeds=[(101.016,.3125,6.5,-.05,0.),(91.165,.3333,9.7,0.,0.),
 (92.176,.1875,8.,.05,0.),(143.818,.75,15.,0.,0.),(115.,.25,9.,.025,0.),(83.,.22,5.,.03,0.),
 (49.,.5,5.,0.,0.),(45.,.4,5.,0.,0.),(34.2,.2,6.,0.,0.)]
 for mode in ['base','clean','all']:
  s=prepare(mode);b=model(s)
  print(mode,'null',b['chi1'],b['chi2'],flush=True)
  out.append(b)
  for seed in (seeds if mode=='base'else seeds[:3]):
   v=model(s,*seed,n=110)
   v['gain']=b['chi']-v['chi'];v['gain1']=b['chi1']-v['chi1'];v['gain2']=b['chi2']-v['chi2']
   out.append(v)
   print(round(time.monotonic()-st,1),mode,*(round(v[k],3) for k in ['init','P','phase','mass','merr_formal','ecc','gain','gain1','gain2']),v['converged'],flush=True)
   save('challenge.json',out)
if __name__=='__main__':run()
