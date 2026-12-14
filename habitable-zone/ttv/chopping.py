"""Analytic, eccentricity-independent synodic information test.
Deck & Agol (2015), equations 9–15, DOI 10.1088/0004-637X/802/2/116.
"""
from full296 import *
from functools import lru_cache
@lru_cache(None)
def terms(pobs,px,ms,jmax=192):
 p1,p2=sorted((pobs,px));a=(p1/p2)**(2/3.)
 # Laplace b_{1/2}^(j) and logarithmic derivatives by periodic quadrature.
 N=16384;u=np.cos(2*np.pi*np.arange(N)/N)
 g=1-2*a*u+a*a
 j=np.arange(1,jmax+1)
 b=np.fft.rfft(g**-.5).real[j]*2/N
 da=np.fft.rfft(a*(u-a)*g**-1.5).real[j]*2/N
 b1=j*(1-p1/p2);k=j*(p2/p1-1)
 if pobs<px:
  ff=-a*(j*(b1*b1+3)*b+2*b1*da-a*(j==1)*(b1*b1+2*b1+3))/(b1*b1*(b1*b1-1))
  jr=max(2,int(np.round(1/(1-p1/p2))))
  sign=-1
 else:
  ff=(j*(k*k+3)*b+2*k*(da+b)-(j==1)*(k*k-2*k+3)/a**2)/(k*k*(k*k-1))
  jr=max(1,int(np.round(1/(p2/p1-1))))
  sign=1
 amps=ff*pobs*1440*M0/ms/(2*np.pi)
 return j,amps,jr,sign
def vectors(o,px,ph,ms):
 j,c,jr,sign=terms(o.p,px,ms)
 theta=2*np.pi*sign*((o.expected-550.)/px-ph);m=jr*theta
 syn=np.sin(theta[:,None]*j[None,:])@c
 pure=syn-c[jr-1]*np.sin(m)
 return syn,pure,np.column_stack([np.sin(m),np.cos(m)]),jr,c
def project(o,syn,extras):
 x=np.column_stack([o.x,*extras])/o.noise[:,None]
 def resid(v):
  b=v/o.noise
  return b-x@np.linalg.lstsq(x,b,rcond=1e-9)[0]
 return resid(syn),resid((o.tobs-o.expected)*1440)
def diag(o,px,phi,mass,ms,include=None):
 syn,ch,ex,jr,c=vectors(o,px,phi,ms)
 alt=[ex]
 if include is not None:
  w=2*np.pi*o.expected*include
  alt+=[np.column_stack([np.cos(w),np.sin(w)])]
 u,y=project(o,ch,alt)
 # Empirical derivative in the low-mass, zero-eccentricity two-body limit.
 z=template([o],ms,px,phi,mass=.01,steps=72)
 if z is not None:
  zdir,r=project(o,z/.01,[])
  analytic,_=project(o,syn,[])
  rms=np.linalg.norm(zdir-analytic)/np.linalg.norm(analytic)
  corr=zdir@analytic/np.linalg.norm(zdir)/np.linalg.norm(analytic)
 else:rms=corr=None
 model,x=project(o,ch,[ex]);c1=x@model/np.linalg.norm(model)
 return dict(ko=o.ko,n=o.n,p=o.p,median_err=np.median(o.noise),jr=jr,synodic=abs(1/o.p-1/px)**-1,coefs_min_per_Me=c[:12].tolist(),phase=phi,metric=np.linalg.norm(u),z_exp=mass*np.linalg.norm(u),first_amplitude=abs(c[0])*mass,raw_z=y@u/np.linalg.norm(u),z_without_known_ef=c1,numeric_rms=rms,corr=corr,aux=[float(y@u),float(u@u)])
def combine(obj,zz,px,phase,mass,ms,known=None):
 checks=[diag(o,px,phase,mass,ms,known)for o in zz]
 dot,qq=np.sum([g['aux']for g in checks],axis=0)
 obj.update(P=px,phase=phase,mass=mass,Mstar=ms,components=checks,z_expected=np.sqrt(qq)*mass,z_observed=dot/np.sqrt(qq),chop_mass=dot/qq,conditional_err=1/np.sqrt(qq))
 print(obj['num'],obj['mode'],round(px,3),round(mass,2),'sig expected/observed',round(obj['z_expected'],2),round(obj['z_observed'],2),'m+',round(obj['chop_mass'],2),round(obj['conditional_err'],2),'rms',max(round(x['numeric_rms'],4)for x in checks))
 return obj
def run():
 out=[]
 for mode in ['base','clean','all']:
  s=System(mode);zz=s.clocks[-2:];known=abs(2/zz[1].p-1/zz[0].p)
  for z in load('full296.json'):
   if z['mode']==mode and z['loss']=='linear'and z['converged'] and 'P'in z:
    out.append(combine(dict(num=1422,mode=mode),zz,z['P'],z['phase'],z['mass'],s.ms,known))
  t=prepare(mode)
  for z in load('challenge.json'):
   if z['mode']==mode and z['init']in [91.165,101.016,34.2]:
    out.append(combine(dict(num=2529,mode=mode),t.zz,z['P'],z['phase'],z['mass'],t.ms))
  d,m,_=data();v=dataset(d,m,3444,mode)
  for z in load('minority.json'):
   if z['num']==3444 and z['mode']==mode and z['converged']:
    out.append(combine(dict(num=3444,mode=mode),v.zz,z['P'],z['phase'],z['mass'],v.ms))
 save('chopping.json',out)
if __name__=='__main__':run()
