"""One-event physical fit and conditional posterior predictive C17 timing density.

This is a duration-based orbital prior. There is no measured period yet.
"""
import math,numpy as np
from scipy.special import logsumexp
from single588_challenge import frame,alternate,channels,E,T0,D0,F,save,win,CAD
from physical_k2 import _quadratic_ld,EXPOSURE,geometry,RS,RE,emcee
from rank_k2 import bounds

FIRST=3346.55;LAST=3413.61
def fit_input(source):
 if source.startswith('SAP'):
  n=int(source.split('_')[-1])
  t,y,_=alternate(frame(),'mission','flag'in source,n)
 elif source in ('all','core','r1.50'):
  t,y,_=alternate(frame(),source,False,64)
 else:t,y=channels((E,6))[0][source]
 dil,sig_d=1.008,.012
 z=np.diff(y)[np.diff(t)<1.5*CAD];sig=max(8.,1.4826*np.median(abs(z-np.median(z)))/np.sqrt(2.))
 return t,y,sig,dil,sig_d

def chain(source,degree,bound,seed=212621588,walkers=28,steps=2700,burn=800):
 t,y,sig,dil,sig_d=fit_input(source)
 w=win(t,y,sig,T0,D0,degree,bound)
 intr=abs(w.x)<.235;xx=w.x[intr]
 # The model vanishes outside intr under these bounds. Keep the equivalent
 # kernel submatrix after full-window projection of baseline and covariance.
 K=w.K[np.ix_(intr,intr)]/1.25**2;ky=w.ky[intr]/1.25**2
 dt=xx[:,None]+EXPOSURE*((np.arange(13)+.5)/13.-.5)
 def logp(x):
  off,logd,logk,impact,a,b,ell=x
  if abs(off)>.027 or not -.55<logd<.50 or not -.92<logk<.85 or not 0<=impact<1. or abs(a)>4 or abs(b)>4 or abs(ell)>4:return -np.inf
  D=D0*math.exp(logd);k=.050*math.exp(logk);beta=(1.+k)*impact
  u=.52+.09*a;v=.21+.09*b;factor=dil+sig_d*ell
  if factor<1. or u<0. or u+2*v<0. or u+v>1.:return -np.inf
  dx=(dt-off).ravel()*(2*math.sqrt((1+k)**2-beta**2)/D)
  rho=np.sqrt(beta**2+dx*dx)
  f=_quadratic_ld._quadratic_ld(rho,k,u,v,1)
  h=(1.-f.reshape(len(xx),13).mean(axis=1))*1.e6/factor
  return -h@(ky+.5*(K@h))-.5*(a*a+b*b+ell*ell)
 rng=np.random.default_rng(seed)
 p0=np.zeros((walkers,7))
 for j in range(walkers):
  while True:
   p0[j]=rng.normal(size=7)*[.003,.05,.085,.17,.35,.35,.5]+[0.,-.055,0.,.40,0.,0.,.15]
   if np.isfinite(logp(p0[j])):break
 sampler=emcee.EnsembleSampler(walkers,7,logp)
 sampler.random_state=np.random.RandomState(seed+1).get_state()
 sampler.run_mcmc(p0,steps,progress=False)
 c=sampler.get_chain(discard=burn,thin=10)
 vals=c.reshape(-1,7)
 first,second=c[:len(c)//2].reshape(-1,7),c[len(c)//2:].reshape(-1,7)
 drift=np.max(abs(np.mean(first,axis=0)-np.mean(second,axis=0))/np.std(vals,axis=0))
 a,b,p,s,u,v,q=vals.T
 k=.050*np.exp(p);impact=(1.+k)*s;dur=D0*np.exp(b)
 full=dur*np.sqrt(np.maximum(0.,(1.-k)**2-impact**2)/((1.+k)**2-impact**2))
 model=dict(epoch_bkjd=T0+a,duration_d=dur,rp_rstar=k,impact=impact,ingress_fraction=.5*(1.-full/dur),dilution=dil+sig_d*q,u1=.52+.09*u,u2=.21+.09*v)
 model['depth_ppm']=np.array([(1.-_quadratic_ld._quadratic_ld(np.array([x]),r,j,m,1)[0])*1.e6 for x,r,j,m in zip(impact,k,model['u1'],model['u2'])])
 return model,dict(accept=float(np.mean(sampler.acceptance_fraction)),max_split_drift=drift,sigma_ppm=sig,white_ppm=w.sig,red_ppm=w.red,n=len(vals))

def prior(shape,tag='broad',seed=212621589):
 n=len(shape['impact']);rng=np.random.default_rng(seed)
 z1,z2,z3,z4,z5=rng.normal(size=(5,n))
 if tag=='mk':
  R=.374+.012*z1;M=.365+.011*(.65*z1+.75993*z2)
 else:
  R=.375077+.016*z1;M=.3631+.023*(.65*z1+.75993*z2)
 temperature=(3613. if tag=='mk'else 3457.)+145.*z5
 ecc=np.zeros(n)if tag=='circular'else np.minimum(.60,abs(z3)*(.24 if tag=='wide_e'else .12))
 omega=np.remainder(z4*0.+rng.uniform(0,2*np.pi,n),2*np.pi)
 g=(1.+ecc*np.sin(omega))/np.sqrt(1.-ecc**2)
 chord=np.sqrt((1.+shape['rp_rstar'])**2-shape['impact']**2)
 P=(np.pi*g*shape['duration_d']*geometry(M,R,1.)[1]/chord)**3
 # A single isolated detection in a 79-day observing window conditions phase.
 # The 52.1 d cut conservatively excludes shorter periods for the forecast.
 # It is not a proof of complete coverage, and is challenged separately.
 allowed=(P>=52.1)&(P<=720.)&(R>.2)&(M>.2)
 if tag=='early':allowed=(P>=30.)&(P<=720.)&(R>.2)&(M>.2)
 logw=-(5./3.)*np.log(P/90.)+np.log(g)-.5*np.log(1.-ecc*ecc)
 if tag=='flat':logw*=0.
 logw[~allowed]=-np.inf
 w=np.exp(logw-logsumexp(logw))
 a=geometry(M,R,P)[0];flux=R**2*(temperature/5772.)**4/a**2
 lo,hi=bounds(temperature)[-1],bounds(temperature)[0]
 r=shape['rp_rstar']*R*RS/RE
 j=np.ceil((FIRST-shape['epoch_bkjd'])/P)
 center=shape['epoch_bkjd']+j*P
 seen=center<=LAST
 return dict(**shape,period_d=P,rp_rearth=r,mass=M,radius=R,teff=temperature,flux=flux,ecc=ecc,g=g,weight=w,cycle=j,next_bkjd=center,
             in_c17=seen,in_hz=(flux>=lo)&(flux<=hi))

def quant(p,k):
 s=np.argsort(p[k]);return np.interp([.16,.5,.84],np.cumsum(p['weight'][s]),p[k][s])
def summarize(source,d,b,label,p,diag):
 w=p['weight']
 row=dict(source=source,degree=d,bound=b,prior=label,**diag,ess=1./(w@w),p_in_c17=w@p['in_c17'],p_hz=w@p['in_hz'],p_small=w@(p['rp_rearth']<=2.5))
 for k in ('epoch_bkjd','duration_d','ingress_fraction','depth_ppm','rp_rstar','impact','rp_rearth','period_d','flux'):
  row.update({k+tag:u for tag,u in zip(('_16','_50','_84'),quant(p,k))})
 return row

def main():
 allrows=[];summary=[];forecasts=[]
 for i,(src,degree,bound)in enumerate([('SAP_64',1,4.),('SAP_64',2,2.85),('K2SFF',1,4.),('FCOR',1,4.),('PDC',1,4.),('SAP_38',1,4.),('SAP_96',1,4.),('SAP_flag_64',1,4.),('all',1,4.),('r1.50',1,4.)]):
  a,q=chain(src,degree,bound,seed=E+i*100,**(dict(walkers=52,steps=5400,burn=1400)if i==0 else {}))
  tags=['broad','circular','mk','wide_e','early','flat']if i==0 else ['broad']
  for tag in tags:
   p=prior(a,tag);r=summarize(src,degree,bound,tag,p,q);summary.append(r)
   print(src,degree,tag,*[f'{s}={r[s]:.4g}'for s in ('accept','max_split_drift','ess','period_d_50','rp_rearth_50','duration_d_50','p_in_c17','p_hz')],flush=True)
   if i==0 and tag=='broad':
    for j in np.flatnonzero(p['weight']>0):
     allrows.append({k:x[j]for k,x in p.items()})
    for j,u in enumerate(np.linspace(FIRST,LAST,69)[:-1]):
     v=FIRST+(j+1)*(LAST-FIRST)/68
     m=(p['next_bkjd']>=u)&(p['next_bkjd']<v)
     forecasts.append(dict(start=u,end=v,weight=p['weight']@m))
    save(F/'single_posterior.csv',allrows);save(F/'time_probability.csv',forecasts)
 a,q=chain('SAP_64',1,4.,seed=E+907,walkers=40,steps=4500,burn=1200)
 summary.append(summarize('SAP_64',1,4.,'independent_seed',prior(a,seed=E+908),q))
 save(F/'shape_stress.csv',summary)
if __name__=='__main__':main()
