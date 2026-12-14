"""Local quadratic removal jointly with a finite-exposure transit model."""
from pathlib import Path
import numpy as np
from scipy.ndimage import median_filter
from discovery import loaded,BASE
import csv,functools
from engine import times
import usp
LC=.02043360
STEP=LC/2.
def residual(t,p,e):
 return (t-e+.5*p)%p-.5*p
def mad(x):
 return 1.482602218505602*float(np.median(np.abs(x-np.median(x))))
def opaque(u):
 x=np.minimum(1.,2.*abs(u))
 return np.minimum(1.,(1.-x)/.21)*(.82+.18*np.sqrt(1.-x*x))
def shape(t,d,cad=LC,n=9):
 return opaque((t[...,None]+((np.arange(n)+.5)/n-.5)*cad)/d).mean(axis=-1)
@functools.lru_cache(None)
def mask(k,skip=False):
 with (BASE/'masks.csv').open()as f:
  keep=[r for r in csv.DictReader(f)if int(r['kepid'])==k and r['mode']=='hard']
 if skip:
  assert type(skip)==str and skip.startswith('Kepler-') and sum(r['label']==skip for r in keep)==1
 return tuple((float(r['period']),float(r['epoch']),float(r['halfwidth_days']))for r in keep if r['label']!=skip)
def prepare(k,disk=None,injection=None,aperture='pdc',extra=(),unmask=False,config=usp.NOMINAL,strict=False,null=None,report=None):
 rows=[];known=mask(k,unmask)+tuple(extra)
 for z,t,s,p in loaded(k,disk):
  valid=np.ones(len(t),bool)
  for per,ep,d in known:valid&=abs(residual(t,per,ep))>d
  if valid.sum()<100:continue
  t,p,s=t[valid],p[valid],s[valid]
  if min(np.median(p),np.median(s))<=0.:continue
  crowd=np.clip(z['CROWDSAP']or 1.,.15,1.)
  if injection is not None:
   model,inverted=injection;loss=inverted*injected(t,model)/model.get("Rscale",1.)**2
   p=p*(1.-loss);s=s*(1.-crowd*loss)
  y=1e6*(1.-p/np.median(p))
  ys=1e6*(1.-s/np.median(s))/crowd
  if k==usp.STAR:
   if null is not None:y,ys=usp.pseudo(t,y,ys,null,z['q'])
   if strict:
    m=abs(residual(t,usp.P,usp.E))>usp.WIN
    t,y,ys=t[m],y[m],ys[m]
   else:
    y,ys,pars=usp.remove(t,y,ys,config)
    if report is not None:report.append(dict(q=z['q'],**pars))
  if aperture=='sap':y=ys.copy()
  j=np.rint(t/STEP).astype(int)
  assert np.all(np.diff(j)>0)
  delta=np.diff(y)[np.diff(j)==2]
  if len(delta)<90:continue
  sigma=max(3.,mad(delta)/2**.5)
  # Clip only isolated cadence spikes relative to both adjacent samples, on both signs.
  med=median_filter(y,size=3,mode='nearest');rob=med+np.clip(y-med,-6.5*sigma,6.5*sigma)
  a,b=int(j[0]),int(j[-1]);ix=j-a
  u=np.zeros(b-a+1);u[ix]=1.
  v=np.zeros_like(u);v[ix]=rob
  rows.append((z,t,y,ys,sigma,a,b,u,v))
 return rows
@functools.lru_cache(None)
def template(d):
 radius=int(max(12,np.ceil(2.75*d/STEP)))
 u=np.arange(-radius,radius+1)*STEP
 x=u/(radius*STEP)
 tr=shape(u,d)
 return x,tr
def estimate(u,v,sigma,d):
 x,b=template(d)
 if len(u)<=len(x):return None
 dot=lambda a,h:np.correlate(a,h,'same')
 xx=x*x
 a0=dot(u,np.ones_like(x));a1=dot(u,x);a2=dot(u,xx);a3=dot(u,x*xx);a4=dot(u,xx*xx)
 y0=dot(v,np.ones_like(x));y1=dot(v,x);y2=dot(v,xx)
 b0=dot(u,b);b1=dot(u,b*x);b2=dot(u,b*xx)
 v0=dot(u,b*b);q=dot(v,b)
 # Inverse Gram matrix for [1, t, t²] at each candidate center.
 aa=a2*a4-a3*a3;ab=a2*a3-a1*a4;ac=a1*a3-a2*a2
 bb=a0*a4-a2*a2;bc=a1*a2-a0*a3;cc=a0*a2-a1*a1
 det=a0*aa+a1*ab+a2*ac;di=1./np.maximum(1.e-8,det)
 c0=(aa*b0+ab*b1+ac*b2)*di
 c1=(ab*b0+bb*b1+bc*b2)*di
 c2=(ac*b0+bc*b1+cc*b2)*di
 info=v0-c0*b0-c1*b1-c2*b2
 depth0=q-c0*y0-c1*y1-c2*y2
 valid=(a0>=9.)&(a0>.31*len(x))&(v0>.27*np.sum(b*b))&(info>.15*np.sum(b*b))&(det>1.e-6)&(abs(a1)<.30*a0)
 inv=np.sqrt(np.maximum(1.e-8,info))
 if sum(valid)<96:return None
 z=depth0/inv
 yy=dot(v*v,np.ones_like(x))
 quad=di*(aa*y0*y0+2.*ab*y0*y1+2.*ac*y0*y2+bb*y1*y1+2.*bc*y1*y2+cc*y2*y2)
 resid=np.sqrt(np.maximum(0.,(yy-quad-z*z)/np.maximum(1.,a0-4.)))
 typical=max(.82*sigma,float(np.median(resid[valid])))
 inflation=np.maximum(1.,resid/(1.38*typical))
 scale=max(.82*sigma,mad((z/inflation)[valid]))*inflation
 return np.where(valid,z/scale,0.),np.where(valid,inv/scale,0.)
def maps(rows,d):
 i0=min(r[5]for r in rows);n=max(r[6]for r in rows)-i0+1
 z=np.zeros(n);w=np.zeros(n)
 for m,t,y,s,sd,a,b,u,v in rows:
  hit=estimate(u,v,sd,d)
  if hit is None:continue
  z[a-i0:b+1-i0],w[a-i0:b+1-i0]=hit
 return i0,z,w
def injected(t,u):
 # Circular sky chord. Quadratic limb darkening, 17 time nodes, 21 equal-area rings
 # by 36 azimuths over the *planet* disc. Discovery search uses a different trapezoid.
 p,e,d,b,a,r=[u[j]for j in ('P','E','d','b','a','rr')]
 dt=t-times(u,np.rint((t-e)/p));out=np.zeros_like(dt);h=abs(dt)<.5*(d+LC)
 wt=.5;quad=.18
 x=dt[h,None]+((np.arange(17)+.5)/17-.5)*LC
 z=np.sqrt(b*b+(a*a-b*b)*np.sin(2.*np.pi*x/p)**2)
 r2=(r*np.sqrt((np.arange(21)+.5)/21.))[:,None]
 da=r2*np.cos(2.*np.pi*(np.arange(36)+.5)[None,:]/36)
 sq=z[:,:,None,None]**2+r2[None,None,:,:]**2+2*z[:,:,None,None]*da[None,None,:,:]
 mu=np.sqrt(np.maximum(0.,1.-sq));disk=(sq<=1.)*(1.-wt*(1.-mu)-quad*(1.-mu)**2)
 out[h]=r*r*disk.mean(axis=(1,2,3))/(1.-wt/3.-quad/6.)
 return out
