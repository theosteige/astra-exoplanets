"""Kepler-974 ultra-short known planet. Only the clock in Lissauer et al. (2024) and its tabulated errors are used."""
import numpy as np,itertools

STAR=5080636;P=.17689174;E=844.602329;H=.668247;WIN=.042225126666558005
LC=.02043360
# Two standard errors in published period, epoch, duration and in the fitted amplitude.
NOMINAL=(0.,0.,0.,0.)
CORNERS=tuple(itertools.product((-2.,2.),repeat=4))
def profile(t,config=NOMINAL):
 a,b,c,w=config;p=P+a*7.e-8;e=E+b*.000910;d=(H+c*.046705)/24.
 # Integrate a trapezoid with 0.14-duration ingress.
 x=(t-e+.5*p)%p-.5*p
 v=(x[:,None]+((np.arange(17)+.5)/17.-.5)*LC)/d
 return np.clip((.5-abs(v))/.14,0.,1.).mean(axis=1)
def fit(t,y,h):
 i=np.diff(t)<1.1*LC
 x=np.diff(h)[i];d=np.diff(y)[i]
 assert len(d)>=80 and x@x>1.
 d=d-np.median(d);sig=max(3.,1.4826*np.median(abs(d)));ok=np.ones(len(d),bool)
 for it in range(3):
  den=x[ok]@x[ok];assert den>1.
  amp=(x[ok]@d[ok])/den
  if it<2:ok=abs(d-amp*x)<5.*sig
 z=x*(d-amp*x)*ok
 groups=np.floor((t[1:][i]-t[0])).astype(int)
 sums=np.bincount(groups,weights=z)
 # Conservative daily cluster score with a lower bound from differenced scatter.
 se=max(np.linalg.norm(sums)/den,sig/np.sqrt(den))
 return amp,se
def remove(t,y,s,config=NOMINAL):
 h=profile(t,config);c=config[-1]
 a,b=fit(t,y,h);u,v=fit(t,s,h)
 return y-(a+c*b)*h,s-(u+c*v)*h,dict(ppm=a,se=b,sap=u,sap_se=v)
def pseudo(t,y,s,null,q):
 # Rotate paired, de-planetized residuals by a common number of observed points within this quarter.
 # Reintroduce a perturbed USP at its observed clock, then re-estimate its nuisance coefficients.
 pdc,sap,v=remove(t,y,s)
 timing=np.random.default_rng(57140871+null)
 delta=np.clip(timing.normal(size=3),-2.,2.)
 rng=np.random.default_rng(7041651+97*null+q)
 step=int(rng.integers(len(t)//9,len(t)-len(t)//9))
 h=profile(t,(*delta,0.))
 e=np.clip(rng.normal(),-2.,2.)
 return np.roll(pdc,step)+(v['ppm']+e*v['se'])*h,np.roll(sap,step)+(v['sap']+e*v['sap_se'])*h
def smoke():
 t=np.arange(130.,223.,LC);rng=np.random.default_rng(36912)
 y=rng.normal(0.,203.,len(t))+profile(t)*147.+240.*np.sin(2*np.pi*t/13.)
 a,b,u=remove(t,y,1.18*y)
 c,d,v=remove(t,-y,-1.18*y)
 assert max(abs(a+c))<1.e-8 and abs(u['ppm']-147.)<3.5*u['se']
 print('Synthetic nuisance fit',u)
 for w in CORNERS:
  x,s,f=remove(t,y,y,w);assert np.isfinite(x).all()
 print('Stress scenarios',len(CORNERS))
if __name__=='__main__':smoke()
