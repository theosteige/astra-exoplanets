"""Estimate transit timing offsets for prior planets using discovery photometry."""
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import csv,math,numpy as np
from optics_fetch import read,roster,ROOT,sha
from optics_plan import known
from search import CAD,code,mad
from joint import shape
from depth_stress import save

OUT=Path('findings/optics')
INPUTS='451dc9fb97a965e817665e0a2ace7133e7d5dcae6d31488093471c701f83f34a'
RES=211924657
DT=CAD/6.
@lru_cache()
def refs():
 rows=defaultdict(list)
 for z in csv.DictReader(open('design/history.csv')):
  if z['pl_orbper']and z['pl_tranmid']:rows[int(z['epic'])].append(z)
 return rows

def clocks(r,c,order="inner_first"):
 systems=[]
 for z in refs()[r.epic]:
  if z['default_flag']!='1'or z['disposition']=='FALSE POSITIVE':continue
  if z['pl_name']=='K2-18 c':continue
  p=float(z['pl_orbper']);e=float(z['pl_tranmid'])-2454833.
  if abs(e)>100000:e=float(z['pl_tranmid'])
  if r.epic==RES:
   # Alternative catalog solutions quote local osculating periods near each
   # Kepler visit. These are starting values only for the two discovery visits.
   if c==5 and z['pl_name'].endswith('b'):p,e=2.644646,2306.35327
   elif c==18 and z['pl_name'].endswith('b'):p,e=2.6698,3467.4345
   elif c==18:p,e=3.9663,3466.6019
  D0=1.815*r.r*(p/r.mass)**(1./3.)/24
  duration=float(z['pl_trandur']or 0)/24
  if not .30*D0<=duration<=1.5*D0:duration=.84*D0
  depth=1.e6*(float(z['pl_rade']or 1.6)/(109.076*r.r))**2
  systems.append(dict(name=z['pl_name'],p=p,ref=e,duration=duration,depth=depth))
 if r.epic==RES and order!='outer_first':return sorted(systems,key=lambda x:x['p'])
 return sorted(systems,key=lambda x:-x['depth'])

def signal(t,y):
 t=np.ascontiguousarray(t,float);y=np.ascontiguousarray(y,float)
 sig=max(8.,mad(np.diff(y)[np.diff(t)<1.45*CAD])/math.sqrt(2))
 return t,y,sig

def grid(series,times,offset,D):
 t,y,sig=series
 data=np.empty((len(times),len(offset),4),float)
 for center,a in zip(times,data):
  assert code().filter_k2(t.ctypes.data,y.ctypes.data,len(t),sig,center+offset[0],len(offset),DT,D,CAD,a.ctypes.data)
 depth,w,cov,s=np.moveaxis(data,2,0)
 w=np.where(cov>.46,w/np.maximum(1.,s/1.55),0.)
 return depth,w

def track(d,w,offset,guess):
 # Dynamic programming with an adjacent-cycle timing penalty. Common depth
 # over a visit. A gap has zero likelihood weight and propagates the prior.
 steps=-.5*((offset[:,None]-offset[None,:])/.009)**2
 winner=None
 for dep in guess*np.array([.22,.40,.62,.84,1.03,1.31,1.67]):
  score=(dep*w)*(np.clip(d*w,-30.,30.)-.5*dep*w)
  a=score[0]-.5*(offset/.130)**2
  back=[]
  for row in score[1:]:
   z=a[:,None]+steps
   ix=z.argmax(axis=0)
   a=z[ix,np.arange(len(offset))]+row-.5*(offset/.27)**2
   back.append(ix)
  last=int(np.argmax(a));indices=[last]
  for ix in reversed(back):indices.append(int(ix[indices[-1]]))
  if winner is None or a[last]>winner[0]:winner=(a[last],np.array(indices[::-1]))
 return winner

def fit(r,c,values,z):
 t,y,sig=values;P,E,D0=z['p'],z['ref'],z['duration']
 cycles=np.arange(math.ceil((t[0]-E-.08)/P),math.floor((t[-1]-E+.08)/P)+1,dtype=int)
 if len(cycles)==0:return
 nominal=E+P*cycles
 ttv=r.epic==RES
 radius=min(.25*P,.24 if ttv else max(.055,min(.155,1.1*D0)))
 n=int(math.ceil(radius/DT));offset=DT*np.arange(-n,n+1)
 trial=None
 for scale in (.48,.66,.83,1.,1.17,1.39):
  D=max(.78*CAD,D0*scale)
  d,w=grid(values,nominal,offset,D)
  amp=np.clip(d*w,-35.,35.)
  if ttv:
   val,path=track(d,w,offset,z['depth'])
  else:
   sums=np.sum(amp*w,axis=0);wt=np.sum(w*w,axis=0)
   scores=np.divide(sums,np.sqrt(wt),out=np.zeros_like(sums),where=wt>0.)
   merit=.5*np.maximum(0.,scores)**2-.5*(offset/max(.008,min(.05,D0*.48)))**2
   k=int(np.argmax(merit));val=merit[k];path=np.full(len(nominal),k)
  val-=.5*(math.log(scale)/.42)**2
  if trial is None or val>trial[0]:trial=val,D,path,d,w
 score,D,path,d,w=trial
 ix=np.arange(len(cycles));wv=w[ix,path];dv=d[ix,path]
 weight=wv@wv;observed=int(np.sum(wv>0.))
 depth=float(np.sum(dv*wv**2)/weight)if weight>0 else 0.
 sn=depth*math.sqrt(weight)
 take=sn>=(8. if ttv else 4.5)and observed>=min(2,len(cycles))
 if not take:D=D0;path=np.full(len(nominal),n)
 times=nominal+offset[path]
 return dict(name=z['name'],period=P,origin=E,D=D,nominal=nominal,cycle=cycles,times=times,
             used=take,ttv=ttv,fit_z=sn,supported=observed,opt_depth=depth,merit=score)

def measure(series,model):
 d,w=grid(series,model['times'],np.array([0.]),model['D'])
 w=w[:,0];d=d[:,0];z=d*w
 # A common clipped depth reduces the effect of unresolved overlaps.
 valid=w>0
 if valid.sum()<1:return 0.,0.,d,w
 m=np.median(d[valid]);cap=4.*max(np.median(1./w[valid]),mad(d[valid]))
 u=np.clip(d,m-cap,m+cap);dep=np.sum(u*w*w)/np.sum(w*w)
 return dep,dep*math.sqrt(w@w),d,w

def template(t,model):
 h=np.zeros(len(t));mask=np.zeros(len(t),bool)
 for u in model['times']:
  sl=slice(*np.searchsorted(t,[u-model['D']-CAD,u+model['D']+CAD]))
  h[sl]+=shape(t[sl]-u,model['D'])
  mask[sl]|=abs(t[sl]-u)<.67*model['D']+.64*CAD
 return h,mask

def residual(camp,models):
 result={};stats=[];event=[]
 for tag,(tt,ff)in camp.items():
  t,y,sig=signal(tt,ff.copy());mask=np.zeros(len(t),bool)
  for m in models:
   dep,z,d,w=measure((t,y,sig),m)
   use=bool(m['used']and z>2.5 and dep>0.)
   h,k=template(t,m)
   if use:y+=h*dep
   mask|=k
   x=dict(source=tag,name=m['name'])
   stats.append(dict(**x,period=m['period'],epoch=m['origin'],duration=m['D'],ttv=m['ttv'],fit_z=m['fit_z'],supported=m['supported'],timing_fit=m['used'],removed=use,depth=dep,z=z,peak_to_peak_minutes=np.ptp(m['times']-m['nominal'])*1440))
   for j,cycle in enumerate(m['cycle']):
    event.append(dict(**x,cycle=int(cycle),nominal=m['nominal'][j],fitted=m['times'][j],offset_min=(m['times'][j]-m['nominal'][j])*1440,d=d[j],w=w[j],z=d[j]*w[j]))
  result[tag]=(t,y,mask,sig)
 return result,stats,event

def recover_grazing(t,y,sig,z):
 # The discovery-only K2SFF search in optics_resonance.py succeeds near
 # phase 2310.67. A single ephemeris extrapolated from later catalog epochs
 # is inaccurate in this visit. Keep this adaptive correction explicit.
 p,e,D=4.0072,2310.67012,.55/24
 cycle=np.arange(math.ceil((t[0]-e-.08)/p),math.floor((t[-1]-e+.08)/p)+1,dtype=int)
 u=e+p*cycle
 d,sn,b,w=measure((t,y,sig),dict(times=u,D=D))
 return dict(name=z['name'],period=p,origin=e,D=D,nominal=u,cycle=cycle,times=u,used=sn>4.5,ttv=False,fit_z=sn,supported=int(np.sum(w>0)),opt_depth=d,merit=.5*sn**2)

def process(e,order="inner_first"):
 if sha((ROOT/'receipts.csv').read_bytes())!=INPUTS:raise ValueError('wrong discovery ledger')
 obs=read(e);r=roster()[e];rows=[];events=[];data={}
 for c,camp in obs.items():
  assert c in r.train and c not in r.test
  t,y,sig=signal(*camp['FCOR']);y=y.copy();models=[]
  for z in clocks(r,c,order):
   if e==RES and c==5 and z['name']=='K2-146 c'and order=='inner_first':m=recover_grazing(t,y,sig,z)
   else:m=fit(r,c,(t,y,sig),z)
   if m is None:continue
   models.append(m)
   if m['used']:
    dep,sn,_,_=measure((t,y,sig),m)
    if sn>2.5:y+=template(t,m)[0]*dep
  transformed,table,ev=residual(camp,models)
  label=dict(epic=e,campaign=c)
  rows.extend(dict(**label,**v)for v in table)
  events.extend(dict(**label,**v)for v in ev)
  data[c]=(camp,transformed)
 return data,rows,events

def run():
 _,trial,events0=process(RES,'outer_first')
 save(OUT/'failed_outer_first.csv',events0)
 save(OUT/'failed_catalog_c5.csv',process(RES,'catalog')[1])
 rows=[];events=[]
 for e in roster():
  data,a,ev=process(e);rows.extend(a);events.extend(ev)
  for v in a:
   if v['source']=='FCOR':
    print(e,v['campaign'],v['name'],round(v['duration']*24,2),round(v['depth']),round(v['z'],2),round(v['peak_to_peak_minutes'],1),flush=True)
 save(OUT/'timing.csv',rows);save(OUT/'events.csv',events)
if __name__=='__main__':run()
