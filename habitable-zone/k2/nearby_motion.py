"""Challenge signed discovery clocks using the mission aperture and pointing histories.

For every exposure, model the logarithmic aperture flux on surrounding points
close in detector position and time. Train the prediction with the entire
local +/-0.18 d interval removed, without referring to the selected ephemeris.
"""
from nearby_compare import selection,fetch,ROOT,roster,seq,event_windows,stat2,parity,save,shift_scores,margins
from acquire import A,sha
from joint import shape,mad
from scipy.spatial import cKDTree
from astropy.io import fits
import math,json,numpy as np
def raw_points(v):
 e,c=v['epic'],v['camp'];r=roster()[e]
 if c not in r.train or c in r.test or v not in selection():raise ValueError('not discovery')
 src=fetch(v)['SAP'][0][-1]
 f=A/f'nearby_check/{e}_{c}.fits';assert sha(f.read_bytes())==src['sha256']
 with fits.open(f,memmap=False)as h:
  z=h[1].data;t=z['TIME'].astype(float);y=z['SAP_FLUX'].astype(float);q=z['SAP_QUALITY'].astype(int)
  cad=z['CADENCENO'].astype(int);x=z['POS_CORR1'].astype(float);u=z['POS_CORR2'].astype(float)
  fires=t[np.isfinite(t)&((q&1572864)!=0)]
  valid=np.isfinite(t+y+x+u)&(y>0)&((q&1130799)==0)
  dt=float(np.nanmedian(np.diff(t)[np.diff(cad)==1]))
  return t[valid],y[valid],x[valid],u[valid],cad[valid],fires,dt

def local(t,f,x,y,days=.18,scale=.075,span=16.,neighbors=56):
 # Local linear correction in time, quadratic in the two detector coordinates.
 # Every point uses the same time exclusion and geometry scales.
 data=np.column_stack([t/span,x/scale,y/scale])
 tree=cKDTree(data);z=np.log(f);out=np.empty(len(t));condition=np.empty(len(t))
 for i in range(0,len(t),128):
  ix=np.arange(i,min(i+128,len(t)))
  d,j=tree.query(data[ix],k=neighbors+40,workers=1)
  d[abs(t[j]-t[ix,None])<=days]=np.inf
  order=np.argsort(d,axis=1)[:,:neighbors];j=np.take_along_axis(j,order,axis=1)
  d=np.take_along_axis(d,order,axis=1);assert np.isfinite(d).all()
  step=data[j]-data[ix,None,:];tt,xx,yy=np.moveaxis(step,2,0)
  X=np.stack([np.ones_like(tt),tt,xx,yy,xx**2,xx*yy,yy**2],axis=2)
  prior=np.diag([1.e-9,1.e-3,1.e-4,1.e-4,.01,.01,.01])
  wbase=np.exp(-1.5*(d/d[:,-1,None])**2);w=wbase
  target=z[j];center=np.median(target,axis=1);target-=center[:,None]
  for k in range(3):
   Xw=np.swapaxes(w[:,:,None]*X,1,2)
   a=Xw@X+prior
   beta=np.linalg.solve(a,Xw@target[:,:,None])
   resid=target-(X@beta)[:,:,0]
   s=np.maximum(np.median(abs(resid),axis=1)*1.4826,.001)
   w=wbase/(1.+(resid/(4*s[:,None]))**4)
  out[ix]=center+beta[:,0,0]
  condition[ix]=np.linalg.inv(a)[:,0,0]
 return np.expm1(z-out)*1.e6,condition
def run():
 table=[];events=[];roll=[]
 for row in selection():
  t,f,x,y,cad,fires,step=raw_points(row);v=dict(row);p=v['period'];first=v['first'];d=v['duration']
  v['last']=first+math.floor((t[-1]-first+.5*d)/p)*p
  k0=dict(epic=v['epic'],campaign=v['camp'],sign=v['sign'])
  for j in range(math.ceil((t[0]-first-.5*d)/p),math.floor((t[-1]-first+.5*d)/p)+1):
   tc=first+j*p;h=shape(t-tc,d);k=h>.08
   if not k.any():continue
   def mid(a):return float(np.sum(a*h)/h.sum())
   roll.append(dict(**k0,cycle=j,tc=tc,n=int(k.sum()),cadence_mod_12=int(cad[np.argmax(h)]%12),
     period_cadences=p/step,period_rolls=p/(12*step),nearest_fire_h=24*np.min(abs(fires-tc),initial=np.inf),
     pos_corr1=mid(x),pos_corr2=mid(y),aperture_trajectory=mid(f)/np.median(f),flux_percentile=float(np.mean(f<mid(f)))))
  for scale,span,n in [(.055,8.,38),(.085,20.,64),(.14,24.,96)]:
   z,lev=local(t,f,x,y,scale=scale,span=span,neighbors=n)
   sig=max(8.,mad(np.diff(z)[np.diff(t)<1.45*.0204335])/math.sqrt(2.))
   obs=[(v['camp'],t,z,sig)]
   w=event_windows(obs,v,1,4.,preserve=True);q,ev=stat2(w,v)
   if not q:continue
   lab=dict(**k0,scale=scale,days=span,neighbors=n)
   for l in w:l.ky=l.ky*v['sign']
   b=shift_scores([(v['camp'],t,v['sign']*z,sig)],v)
   table.append(dict(**lab,sigma=sig,high_leverage=float(np.mean(lev>1.)),**q,**margins(w,v),**parity(ev),phase_z=b['calibrated'],rank=b['dimming_rank'],nphase=b['nphase']))
   events.extend({**lab,**a}for a in ev)
   if scale==.085:print(v['epic'],v['sign'],'sigma',round(sig),'z',round(q['z'],2),'drop',round(q['drop'],2),'phase',round(b['calibrated'],2),flush=True)
 for k,rows in [('pointing',roll),('local',table),('local_events',events)]:save(ROOT/(k+'.csv'),rows)
if __name__=='__main__':run()
