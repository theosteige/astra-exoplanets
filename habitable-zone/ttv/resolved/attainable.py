"""Static toy model for scheduling. No data points are read or created here."""
from design import *
import numpy as np
from scipy.special import ndtr
from collections import Counter
def geom(z,p,rad,ko,sigma):
 r,m=map(float,[z['R'],z['M']])
 half=(r+.0091577*rad)*.00465047/(m*(p/365.256)**2)**(1/3.)
 if not ko or sigma is None:return half
 ref=max(float(v['koi_period'])for v in ko)
 refwidth=r*.00465047/(m*(ref/365.256)**2)**(1/3.)
 inclination=refwidth*((np.arange(400)+.5)/200.-1.)
 s=np.deg2rad(sigma)
 return np.mean(ndtr((half-inclination)/s)-ndtr((-half-inclination)/s))
def exposure(z,cal,masks,ko):
 p0=float(z['P']);p1=float(z['end']);k=z['KIC'];masks=[v for v in masks if v['kepid']==k]
 qs={int(n):label for label in ['train','test']for n in z[label].split()};ko=[v for v in ko if v['kepid']==k and v['koi_disposition']=='CONFIRMED']
 # Conservative toy model treats active seconds as a continuous shortened span.
 total=sum(cal[n][1]-cal[n][0]for n in qs);usable=max(.40,min(.95,float(z['dutycycle'])*float(z['dataspan'])/total))
 noise=np.array([1.35,1.,.85]);expected=np.zeros((3,3,2));cap=0
 for j in range(19):
  p=p0*(p1/p0)**((j+.5)/19)
  if not float(z['pmin'])<=p<=float(z['pmax']):continue
  phase=(np.arange(91)+.5)/91.*p;seen={role:np.zeros(len(phase))for role in ['train','test']}
  for n,tag in qs.items():
   start,end=cal[n];delta=(end-start)*(1.-usable)*.5
   for cycle in range(math.floor(start/p),math.ceil(end/p)):
    t=phase+cycle*p;valid=(t>=start+delta)&(t<=end-delta)
    for u in masks:
     q=float(u['period']);v=float(u['epoch']);w=float(u['halfwidth_days'])
     valid&=abs((t-v+.5*q)%q-.5*q)>w+.4*float(z['duration'])/24.
    seen[tag]+=valid
  yes=(seen['train']>=3)&(seen['test']>=2);cap+=yes.mean()/19
  bench=float(z['nev']);sigma=1.5 if len(ko)>=2 else 3.
  for rad,occ in [(1.18,.080),(1.48,.070),(1.87,.05),(2.30,.025)]:
   z1=float(z['z16'])*(rad/1.6)**2*(p/(p0*1.16))**.10
   a=z1*np.sqrt(seen['train']/bench);b=z1*np.sqrt(seen['test']/bench)
   gate=ndtr(np.log(np.maximum(a[:,None],1.e-8)/7.2/noise)/.35)*ndtr(np.log(np.maximum(b[:,None],1.e-8)/4.6/noise)/.35)
   transfer=(gate*yes[:,None]).mean(axis=0)
   prob=np.array([geom(z,p,rad,ko,s)for s in [None,sigma,2*sigma]])
   expected[:,:,int(rad>1.6)]+=occ/19.*transfer[:,None]*prob[None,:]
 return cap,expected
def main():
 z=rows(D/'roster.csv');cal={int(v['q']):tuple(map(float,[v['start'],v['end']]))for v in rows(D/'calendar.csv')}
 masks=rows(D/'masks.csv');ko=rows(D/'kois.csv');out=[];ys=[]
 for r in z:
  cap,e=exposure(r,cal,masks,ko);ys.append(e)
  out.append(dict(KIC=r['KIC'],host=r['host'],grade=r['grade'],coverage=cap,independent16=e[1,0,0],independent25=e[1,0,1],toy16=e[1,1,0],toy25=e[1,1,1],pessimistic=e[0,2].sum(),total=e[1,1].sum()))
 save(D/'window.csv',out)
 y=np.array(ys)
 print('GEOMETRY sensitivity model only. Rows noise x1.35, x1, x0.85. Columns independent / nominal coplanarity / weaker. Each pair is ≤1.6 and (1.6,2.5].')
 for tag,f in [('all',lambda r:True),('multi',lambda r:int(r['nknown'])>=2),('single',lambda r:int(r['nknown'])==1),('control-free',lambda r:int(r['nknown'])==0)]:
  a=y[[f(r)for r in z]]
  print(tag,len(a),np.round(a.sum(axis=0),6).tolist())
 print('Leaders',[(r['KIC'],round(r['total'],5)) for r in sorted(out,key=lambda r:-r['total'])[:7]])
if __name__=='__main__':main()
