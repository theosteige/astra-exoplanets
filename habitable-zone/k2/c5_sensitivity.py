"""Discovery-only depth tests with explicit flare and alternate-period diagnostics."""
from c5_resilience import *
from astropy.timeseries import LombScargle
import math

def event_windows(seq,v,degree=1,bound=4.,preserve=True,exclude=0):
 # Fixed 4-duration half-windows. A symmetric threshold flags isolated excursions
 # outside every event and excludes the immediately adjacent frames as a stress test.
 w=[];p,e,D=v['period'],v['first'],v['duration'];n=max(1,int(np.rint((v['last']-e)/p)))
 for c,t,y,sig in seq:
  lo=math.ceil((t[0]-e-.5*D)/p);hi=math.floor((t[-1]-e+.5*D)/p)
  for j in range(lo,hi+1):
   if exclude and j%exclude==0:continue
   mid=e+j*p
   k=abs(t-mid)<max(.16,bound*D)
   if k.sum()<9:continue
   x=t[k];z=y[k];dt=x-mid
   outside=abs(dt)>.56*D+.22*CAD
   if outside.sum()<6:continue
   m,b=np.polyfit(dt[outside],z[outside],1)
   y0=z-(m*dt+b);gap=np.median(y0[outside]);center=y0-gap
   pos=np.max(center[outside])/sig;neg=-np.min(center[outside])/sig
   bad=outside&(abs(center)>3.8*sig)
   keep=np.ones(len(x),bool)
   if not preserve:
    for h in dt[bad]:keep&=(abs(dt-h)>1.15*CAD)|~outside
   a=win(x[keep],z[keep],sig,mid,D,degree,bound)
   if not a:continue
   a.camp=c;a.j=j;a.frac=j/n;a.adjacent_plus=float(pos);a.adjacent_minus=float(neg)
   w.append(a)
 return w
def stat2(w,v):
 q,ev=stats(w,v)
 for r,l in zip(ev,w):
  r.update(adjacent_plus=l.adjacent_plus,adjacent_minus=l.adjacent_minus)
 return q,ev

def run():
 out=[];events=[];harmonics=[];rot=[]
 for a in selection():
  e,v=a['epic'],a['trial'];r=sample()[e]
  z=+a['sign']
  keys=dict(epic=e,sign=z,kind=a['kind'],name=a['name'],period=v['period'])
  ds,meta,reset=data(e)
  for src in ds:
   seq=reduce(r,ds[src],reset)
   label=dict(**keys,source=src)
   for c,t,y,sig in seq:
    y1=np.clip(y,-4*mad(y),4*mad(y));ls=LombScargle(t,y1)
    f,pow=ls.autopower(minimum_frequency=.02,maximum_frequency=8,samples_per_peak=10)
    i=pow.argmax()
    rot.append(dict(**label,camp=c,period_peak=1/f[i],power=pow[i],period_over_peak=f[i]*v['period'],power_half=ls.power(2./v['period']),scatter=mad(y),sigma=sig))
   for preserve in [True,False]:
    w=event_windows(seq,v,preserve=preserve)
    q,ev=stat2(w,v)
    if q:out.append(dict(**label,original=preserve,**q))
    events.extend(dict(**label,original=preserve,**t)for t in ev)
   if a['kind']=='known':continue
   for div in [2,3,4,5,6]:
    trial=dict(v,period=v['period']/div)
    w=event_windows(seq,trial,preserve=False,exclude=div)
    q,ev=stat2(w,trial)
    if len(ev)==1:
     b=ev[0];q=dict(n=1,z=b['z'],depth=b['depth'],drop=None,worst=b['z'])
    if q:harmonics.append(dict(**label,div=div,**{k:q[k]for k in ('n','z','depth','drop','worst')}))
  rows=[b for b in out if b['epic']==e and b['sign']==z and b['name']==a['name']]
  event=[b for b in events if b['epic']==e and b['sign']==z and b['name']==a['name'] and not b['original'] and b['source']=='PDC']
  print(e,z,a['name'],'z',*[round(b['z'],2)for b in rows],'adjacent spikes',*[round(b['adjacent_plus']if z>0 else b['adjacent_minus'],1)for b in event],flush=True)
 for tag,rows in [('sidebands',out),('sideband_events',events),('harmonics',harmonics),('rotation',rot)]:save(DEST/(tag+'.csv'),rows)
if __name__=='__main__':run()
