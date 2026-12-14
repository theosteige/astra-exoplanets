"""Secondary discovery search with explicit local lack-of-fit downweighting.

Use exactly the same treatment for upward excursions as for dimmings.
All controls and injections are re-evaluated with this pipeline.
"""
import detect,filtering
from detect import *
from scipy.ndimage import maximum_filter1d
def local(u,v,sigma,d):
 x,b=filtering.template(d)
 if len(u)<=len(x):return None
 dot=lambda a,h:np.correlate(a,h,'same')
 xx=x*x
 a0=dot(u,np.ones_like(x));a1=dot(u,x);a2=dot(u,xx);a3=dot(u,x*xx);a4=dot(u,xx*xx)
 y0=dot(v,np.ones_like(x));y1=dot(v,x);y2=dot(v,xx)
 b0=dot(u,b);b1=dot(u,b*x);b2=dot(u,b*xx)
 v0=dot(u,b*b);q=dot(v,b)
 aa=a2*a4-a3*a3;ab=a2*a3-a1*a4;ac=a1*a3-a2*a2
 bb=a0*a4-a2*a2;bc=a1*a2-a0*a3;cc=a0*a2-a1*a1
 det=a0*aa+a1*ab+a2*ac;di=1./np.maximum(1.e-8,det)
 c0=(aa*b0+ab*b1+ac*b2)*di
 c1=(ab*b0+bb*b1+bc*b2)*di
 c2=(ac*b0+bc*b1+cc*b2)*di
 info=v0-c0*b0-c1*b1-c2*b2
 depth0=q-c0*y0-c1*y1-c2*y2
 valid=(a0>.332*len(x))&(v0>.305*np.sum(b*b))&(info>.155*np.sum(b*b))&(det>1.e-6)&(abs(a1)<.255*a0)
 if sum(valid)<96:return None
 # The baseline + transit residual has four local fitted parameters.
 dev=dot(v*v,np.ones_like(x))-di*(aa*y0**2+bb*y1**2+cc*y2**2+2.*(ab*y0*y1+ac*y0*y2+bc*y1*y2))-depth0**2/np.maximum(info,1.e-5)
 noise=np.sqrt(np.maximum(0.,dev)/np.maximum(1.,a0-4.))
 typical=max(.82*sigma,np.median(noise[valid]))
 # Inflate only high residual windows. Preserve well-fit events.
 inflate=np.maximum(1.,noise/(typical*(1.+.65/np.sqrt(np.maximum(a0-4.,1.)))))
 inv=np.sqrt(np.maximum(1.e-8,info))
 z=depth0/inv/inflate
 scale=max(.74*sigma,mad(z[valid]))
 y=np.where(valid,z/scale,0.)
 w=np.where(valid,inv/scale/inflate,0.)
 # A true isolated transit produces opposite-sign shoulders in the sliding fit.
 # Reduce weights where an adjacent, much larger excursion better fits the data.
 width=max(3,int(np.ceil(2.*d/STEP))*2+1)
 other=maximum_filter1d(abs(y),size=width)
 extra=np.maximum(1.,other/(1.22*abs(y)+2.7))
 return y/extra,w/extra
def start():
 # Filtering selection is scoped to this standalone process.
 filtering.estimate=local
if __name__=='__main__':
 start()
 p=argparse.ArgumentParser();p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=220)
 p.add_argument('--out',type=Path,default=BASE/'second');p.add_argument('--disk',type=Path);p.add_argument('--rich',action='store_true')
 run(p.parse_args())
