"""Finite-exposure quadratic limb-darkening sensitivity models for the K2 candidate.

These fits condition on a dark transiting body around the nominal target and the
chosen integer cycle count. They do not by themselves provide validation.
"""
from ephemeris_k2 import *
from scipy.linalg import block_diag
# Load batman's installed single-thread native kernel directly. The top-level
# package imports a distutils OpenMP compiler probe unavailable on Python 3.12.
import importlib.util as iu
_native=next(Path(iu.find_spec('batman').origin).parent.glob('_quadratic_ld.*.so'))
_spec=iu.spec_from_file_location('_quadratic_ld',str(_native))
_quadratic_ld=iu.module_from_spec(_spec)
_spec.loader.exec_module(_quadratic_ld)
import emcee
from importlib.metadata import version
GM=1.3271244e20;RS=6.957e8;RE=6.3781e6;AU=149597870700.
EXPOSURE=.02043359821692
def geometry(mass,radius,period):
 a=(GM*mass*(period*86400./(2*np.pi))**2)**(1./3.)
 return a/AU,a/(RS*radius)
def representation(pars,speed):
 t0,t57,lr,b,m,r,u,v=pars[:8]
 e,p=initial()[:2]
 P=p+(t57-t0)/(24.*57.)
 M=.185942+.020166*m;R=.21686+.00675687*r
 a,x=geometry(M,R,P)
 return e+t0/24.,P,np.exp(lr),b,M,R,.45+.17*u,.25+.17*v,a,x,np.exp(.20*pars[8])if speed else 1.
def model_setup(w,nsub=11):
 # Analytic projection of the local quadratic baseline with red+white covariance.
 # Integrate the 270-frame long cadence by equal subinterval midpoint quadrature.
 x=np.concatenate([l.x for l in w])
 j=np.concatenate([np.full(len(l.x),l.j)for l in w])
 t=x[:,None]+EXPOSURE*((np.arange(nsub)+.5)/nsub-.5)
 K=block_diag(*[l.K for l in w]);ky=np.concatenate([l.ky for l in w])
 e,p=initial()[:2];central=e+p*j
 def model(v):
  t0,P,k,b,M,R,u1,u2,au,a,g=v
  dt=t+(central-(t0+P*j))[:,None]
  z=np.sqrt(b*b+(a*a-b*b)*np.sin(2.*np.pi*g/P*dt.ravel())**2)
  f=_quadratic_ld._quadratic_ld(z,k,u1,u2,1)
  return (1.-f.reshape(len(j),nsub).mean(1))*1.e6
 def lnprob(pars):
  t0,t57,lr,b,m,r,u,v=pars[:8]
  if abs(t0)>.864 or abs(t57)>.864 or not -4.60517<lr<-.223144 or b<0 or max(abs(m),abs(r))>4:return -np.inf
  phys=representation(pars,len(pars)>8)
  _,_,k,_,_,_,u1,u2,_,_,g=phys
  if b>=1+k or u1<0 or u1+2.*u2<0 or u1+u2>1. or not .45<g<2.2:return -np.inf
  s=model(phys)
  ll=-s@(ky+.5*(K@s))
  ans=ll-.5*(pars[4:]@pars[4:])-np.log1p(k)
  return ans if np.isfinite(ans)else -np.inf
 return model,lnprob
def derive(pars,speed):
 t0,P,k,b,M,R,u1,u2,a,x,g=representation(pars,speed)
 def contact(radius):return P/(np.pi*g)*np.arcsin(np.sqrt(max(0.,radius**2-b**2)/(x*x-b*b)))
 d=contact(1.+k);full=contact(1.-k)
 dep=(1.-_quadratic_ld._quadratic_ld(np.array([b]),k,u1,u2,1)[0])*1.e6
 return dict(epoch_bkjd=t0,period_d=P,duration_d=d,ingress_fraction=.5*(1.-full/d),depth_ppm=dep,
  rp_rstar=k,impact=b,rp_rearth=k*R*RS/RE,star_radius=R,star_mass=M,a_au=a,a_rstar=x,u1=u1,u2=u2,velocity_ratio=g,
  grazing=int(b>1.-k),insolation_3158=R**2*(3158./5772.)**4/a**2,insolation_3435=R**2*(3435./5772.)**4/a**2)
def summary(chain,speed,weight='log'):
 rows=[derive(z,speed)for z in chain];k=np.array([r['rp_rstar']for r in rows])
 wt=k if weight=='linear'else np.ones_like(k);wt=wt/wt.sum()
 def q(a):
  i=np.argsort(a);return np.interp([.025,.16,.5,.84,.975],np.cumsum(wt[i]),a[i])
 out=[]
 for param in rows[0]:
  a=np.array([r[param]for r in rows]);z=q(a)
  out.append(dict(parameter=param,weight=weight,mean=wt@a,sd=np.sqrt(wt@((a-wt@a)**2)),
   p025=z[0],p16=z[1],p50=z[2],p84=z[3],p975=z[4]))
  if param in ['epoch_bkjd','period_d','duration_d','rp_rearth','impact','grazing','velocity_ratio']:
   print(param,weight,np.round(z,8),'mean',round(wt@a,7),flush=True)
  if param=='rp_rearth':
   print('radius probabilities',np.round([wt@(a<=b)for b in [1.6,2.5]],4),flush=True)
 return rows,out
def run(speed=False,steps=2400,nw=36,discard=800):
 label='velocity'if speed else'circular'
 w=views();model,logp=model_setup(w);ndim=9 if speed else 8
 seed=212609826+int(speed);np.random.seed(seed)
 rng=np.random.default_rng(seed)
 positions=[]
 for j in range(nw):
  while True:
   pos=rng.normal(0,.6,size=ndim)
   pos[:2]=rng.normal([.053,-.048],[.09,.10])
   if j<4:pos[2:4]=[np.log(.17),1.01]
   else:pos[2:4]=[np.log(.083),.84]
   pos[2:4]+=rng.normal([0.,0.],[.11,.06])
   if np.isfinite(logp(pos)):break
  positions.append(pos)
 sampler=emcee.EnsembleSampler(nw,ndim,logp)
 print('start',label,'steps',steps,'walkers',nw,'batman',version('batman-package'),'emcee',emcee.__version__,flush=True)
 start=time.monotonic()
 for i,state in enumerate(sampler.sample(positions,iterations=steps),1):
  if i%300==0:print('step',i,round(time.monotonic()-start,1),'s','logpost',round(np.max(state.log_prob),2),flush=True)
 tau=sampler.get_autocorr_time(tol=0,discard=discard)
 print('tau',tau,'acceptance',sampler.acceptance_fraction.mean(),flush=True)
 chain=sampler.get_chain(discard=discard)
 np.savez_compressed('tmp/chain_'+label+'.npz',chain=chain,logp=sampler.get_log_prob(discard=discard))
 # retain a reproducible, randomly thinned joint sample for the ancillary table
 flat=chain.reshape(-1,ndim);n=min(len(flat),4096)
 retain=flat[rng.choice(len(flat),n,replace=False)]
 rows,base=summary(retain,speed);_,linear=summary(retain,speed,'linear')
 save(BASE/(label+'_summary.csv'),base+linear)
 save(BASE/(label+'_samples.csv'),rows)
 info=dict(steps=steps,nwalkers=nw,burn=discard,seed=seed,acceptance=float(sampler.acceptance_fraction.mean()),tau=tau.tolist(),
  nominal_min_effective=float(flat.shape[0]/max(tau)),log_posterior_max=float(sampler.get_log_prob(discard=discard).max()))
 f=BASE/(label+'_run.json')
 if not f.exists():write(f,(json.dumps(info,indent=2)+'\n').encode())
if __name__=='__main__':run(len(sys.argv)>1 and sys.argv[1]=='velocity')
