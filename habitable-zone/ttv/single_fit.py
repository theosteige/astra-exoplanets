"""Discovery profile fits of one known clock and one or two trial companions.

A local optimum does not establish uniqueness. Both apsides are free and
masses are unrestricted through the planetary range. Discovery recurrences
are compared to the best independent linear ephemeris.
"""
from single_scan import *
from scipy.optimize import least_squares
class Clock:
 def __init__(self,d,w,mode='quality',mscale=1.,escale=.045):
  self.mode=mode;self.w=w.iloc[0];self.ms=float(self.w.M)
  self.escale=escale; self.m0=mscale*min(350.,max(.4,1.6*float(self.w.koi_prad)**1.72))
  self.obs=tracks(d,w)[mode];o=self.obs
  self.times=(o.t+np.asarray(d.iloc[o.ix]['O-C'])/1440.)
  self.a=o.t0+o.p*o.k
  self.rawnull=(self.times-self.a)*1440./o.sig
  self.null=self.rawnull@self.rawnull
  self.X=np.column_stack([np.ones(o.n),(self.a-550.)/500.])/o.sig[:,None]
 def bodies(self,x):
  o=self.obs;u,v,h,k,lm=x[:5];ecc=np.hypot(h,k);w=np.arctan2(k,h)
  p=o.p*(1.+v/(500.*1440.));t=o.t0+(u+v*(o.t0-550.)/500.)/1440.
  f=np.pi/2-w;E=2.*np.arctan2(np.sqrt(1.-ecc)*np.sin(f/2.),np.sqrt(1.+ecc)*np.cos(f/2.))
  M=(np.degrees(E-ecc*np.sin(E))+360.*(40.-t)/p)%360.
  q=[(p,self.m0*np.exp(lm),ecc,np.degrees(w),M,0)]
  for i in range(5,len(x),5):
   pp,ph,logm,j,g=x[i:i+5];om=np.degrees(np.arctan2(g,j));e=np.hypot(j,g)
   q.append((pp,np.exp(logm),e,om,(90.+360.*((40.-550.)/pp-ph)-om)%360.,i//5))
  return sorted(q)
 def raw(self,x,steps=27):
  z=self.bodies(x)
  if any(abs(z[i][0]/z[i+1][0]-1)<.028 for i in range(len(z)-1)):return np.full(self.obs.n,1e4)
  ix=next(i for i,y in enumerate(z)if y[-1]==0)
  events=ttvfast.ttvfast([ttvfast.models.Planet(mu*M0,p,e,90.,0.,w,M)for p,mu,e,w,M,j in z],self.ms,40.,z[0][0]/steps,1108.)['positions']
  try:n=events[2].index(-2.)
  except ValueError:n=next((i for i,t in enumerate(events[2])if t<=0.),len(events[2]))
  times=np.asarray(events[2][:n])[np.asarray(events[0][:n])==ix]
  if not len(times)or not np.isfinite(times).all():return np.full(self.obs.n,1e4)
  r=np.searchsorted(times,self.a);lo=(r-1).clip(0,len(times)-1);hi=r.clip(0,len(times)-1)
  t=times[np.where(abs(times[lo]-self.a)<abs(times[hi]-self.a),lo,hi)]
  if np.max(abs(t-self.a))>.2*self.obs.p:return np.full(self.obs.n,1e4)
  return (self.times-t)*1440./self.obs.sig
 def residual(self,x):
  pri=[x[2]/self.escale,x[3]/self.escale,x[4]/.85]
  for i in range(5,len(x),5):pri+=list(x[i+3:i+5]/(self.escale*1.25))
  return np.r_[self.raw(x),pri]
 def setup(self,seeds):
  x=[0.,0.,0.,0.,0.]
  scale=[12.,12.,.02,.02,.5];dd=[.03,.03,.000003,.000003,.00005]
  lo=[-1700.,-4000.,-.16,-.16,-1.6];hi=[1700.,4000.,.16,.16,1.6]
  for u in seeds:
   p,ph,e,w,mass=[u[k]for k in ('P','phase','e','omega','raw_amp')]
   h=e*np.cos(np.radians(w));k=e*np.sin(np.radians(w))
   x+=[p,ph,np.log(np.clip(mass,.03,520.)),h,k]
   scale+=[p*.004,.02,.4,.015,.015];dd+=[p*4e-7,2e-6,.00005,2e-6,2e-6]
   lo+=[.978*p,ph-.32,np.log(.01),-.18,-.18]
   hi+=[1.022*p,ph+.32,np.log(800.),.18,.18]
  x=np.array(x);lo=np.array(lo);hi=np.array(hi)
  for i in range(3):
   z=self.raw(x)
   if np.max(abs(z))>9000:break
   x[:2]+=np.linalg.lstsq(self.X,z,rcond=None)[0]
   x=np.clip(x,lo+1e-5,hi-1e-5)
  return x,lo,hi,np.array(scale),np.array(dd)
 def fit(self,seeds,maxeval=52):
  x,lo,hi,scale,dd=self.setup(seeds)
  def jac(v):
   f=self.residual(v);return np.column_stack([(self.residual(v+t)-f)/h for t,h in zip(np.diag(dd),dd)])
  v=least_squares(self.residual,x,jac=jac,bounds=(lo,hi),x_scale=scale,max_nfev=maxeval,ftol=1.e-5,gtol=1.e-6,xtol=1.e-7)
  w=v.x;z=self.raw(w,54);r=self.raw(w);chi=z@z
  C=np.linalg.pinv(v.jac.T@v.jac)
  model=self.bodies(w);minimum=np.inf;sep=[]
  for a,b in zip(model,model[1:]):
   a1,a2=a[0]**(2/3),b[0]**(2/3);hill=(a1+a2)*.5*((a[1]+b[1])*M0/(3*self.ms))**(1./3.)
   minimum=min(minimum,(a2*(1-b[2])-a1*(1+a[2]))/hill)
   sep.append((a2-a1)/hill)
  delta=self.rawnull**2-z**2
  return dict(chi=chi,objective=2*v.cost,gain=self.null-chi,profile=self.null-2*v.cost,minimum_radial_in_hill=minimum,separation_in_hill=sep,converged=bool(v.success),evaluations=v.nfev,step_error_z=np.max(abs(z-r)),x=w.tolist(),planets=model,period=w[5],mass=np.exp(w[7]),Perr=np.sqrt(max(0.,C[5,5])),Merr=np.exp(w[7])*np.sqrt(max(0.,C[7,7])),peak_contribution=delta.max(),most_influential_N=int(self.obs.k[np.argmax(delta)]),seed=[s['P']for s in seeds])
def choices(h,include_prior):
 out={}
 for tag in ['primary','free_hz','rival','outside','unrestricted','mass3']+(['near']if include_prior else[]):
  if not h.get(tag):continue
  q=h[tag];key=(q['P'],q['phase'],q['e'],q['omega'])
  if key not in out:out[key]=(tag,q)
 return list(out.values())
def run(science=False,which=()):
 if science:
  from singles.discovery import check,result
  a=check();b,j=result(a);assert b==(S/'discovery.csv').read_bytes()and j==load(S/'acquired.json')
  d=pd.read_csv(S/'discovery.csv');m=pd.read_csv(S/'roster.csv')
  cases=load(S/'screen.json');target=S/'profiles.json'
 else:d,m,_=data();cases=load('single_controls.json');target=Path('profile_controls.json')
 assert not which or science
 if which:target=S/'profiles_extra.json'
 out=[]
 for case in cases:
  k=case['koi']
  if not case.get('tracks'):continue
  if which and int(k)not in which:continue
  if science and not which and max(t['primary']['gain']for t in case['tracks'].values())<8.:continue
  w=m[m.KOI.eq(k)];q=d[d.KOI.eq(k)].sort_values('N').reset_index(drop=True)
  modes=['quality','clean','base']if science else['quality']
  for tag in modes:
   if tag not in case['tracks']:continue
   h=case['tracks'][tag];clock=Clock(q,w,mode=tag)
   if clock.obs.n<7:continue
   attempts=[]
   for lab,seed in choices(h,not science):
    f=clock.fit([seed]);attempts.append(dict(trial=lab,**f))
   attempts.sort(key=lambda r:r['objective'])
   out.append(dict(koi=k,mode=tag,n=clock.obs.n,ms=clock.ms,prior_clock_mass=clock.m0,linear_chi=clock.null,truth=case.get('truth'),profiles=attempts))
   print(k,tag,round(clock.null,2),[(v['trial'],round(float(v['period']),4),round(float(v['mass']),3),round(float(v['profile']),2),v['converged'])for v in attempts],flush=True)
   save(target,out)
if __name__=='__main__':
 p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--controls',action='store_true');g.add_argument('--science',action='store_true');p.add_argument('--which',nargs='*',type=int);a=p.parse_args();run(a.science,a.which)
