"""Single-transit, whole-campaign challenge for EPIC 212621588.

The three K2 reductions share pixels. Their statistics are combined by rank,
never by multiplying independent likelihoods. There are no C17 reads here.
"""
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace as NS
import numpy as np
import pandas as pd
from scipy.stats import t as student
from scipy.special import logsumexp
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from physical_k2 import _quadratic_ld,EXPOSURE
from optics_plan import pin
from single588_analogs import ROOT
from single588_pixels import F,E
from isolated_checks import channels,local

STEP=EXPOSURE/4
GRID=np.arange(3346.,3414.,STEP)
DEV=np.arange(2382.,2462.,STEP)
RED=('SAP','FCOR','K2SFF','PDC')
REFERENCE={'SAP':2800.,'FCOR':2800.,'K2SFF':2700.,'PDC':2800.}
SEED=21262158817
DEPTH=np.array([.55,.70,.85,1.,1.15,1.30,1.45])
PRIOR=np.array([.045,.105,.21,.28,.21,.105,.045])
REG=F/'c17'
def mad(x):return 1.4826*np.median(np.abs(x-np.median(x)))
def manifest():
 # Stratified mean of limb-darkened C6 transit shapes, conditioned on an
 # in-window recurrence. Keep the position in the C17 window independent.
 p=pd.read_csv(F/'single_posterior.csv')
 x=np.linspace(-.20,.20,801)
 t=x[:,None]+EXPOSURE*((np.arange(13)+.5)/13.-.5)
 w=(p.weight*p.in_c17).to_numpy()
 assert .25<w.sum()<.95
 c=np.cumsum(w)/np.sum(w)
 rows=np.searchsorted(c,(np.arange(512)+.5)/512)
 a=np.zeros_like(x)
 for u in p.iloc[rows].itertuples(index=False):
  k,b=u.rp_rstar,u.impact
  r=np.sqrt(b*b+(t.ravel()*(2*np.sqrt((1+k)**2-b*b)/u.duration_d))**2)
  f=_quadratic_ld._quadratic_ld(r,k,u.u1,u.u2,1)
  a+=(1.-f.reshape(len(x),-1).mean(axis=1))*1.e6/u.depth_ppm
 a/=len(rows)
 a=np.maximum(0.,a/a.max())
 pin(ROOT/'shape.csv',pd.DataFrame(dict(dt_d=x,relative_depth=a)).to_csv(index=False,lineterminator='\n').encode())
 # Include smoothing of the one-event forecast and 5% uniform uncertainty.
 # A recurrence can appear twice in C17. Each draw has a single vote,
 # divided equally between its predicted transit times inside the window.
 extra=p.next_bkjd+p.period_d
 also=(extra<=3413.61).astype(float).to_numpy()
 bins=np.r_[GRID,GRID[-1]+STEP]-.5*STEP
 h,_=np.histogram(p.next_bkjd,bins=bins,weights=w/(1.+also))
 h+=np.histogram(extra,bins=bins,weights=w*.5*also)[0]
 q=gaussian_filter1d(h,2./STEP,mode='constant',cval=0.)
 q=.95*q/q.sum()+.05/len(q)
 pin(ROOT/'clock.csv',pd.DataFrame(dict(epoch_bkjd=GRID,prob=q)).to_csv(index=False,lineterminator='\n').encode())
 print('Conditional grid',len(q),'step',STEP,'template area',np.trapezoid(a,x),'range relative to uniform',q.min()*len(q),q.max()*len(q))
@lru_cache()
def profile():
 p=pd.read_csv(ROOT/'shape.csv');a=p.dt_d.to_numpy();b=p.relative_depth.to_numpy()
 return a,b,np.trapezoid(b,a)
@lru_cache()
def clock():
 p=pd.read_csv(ROOT/'clock.csv')
 assert np.allclose(GRID,p.epoch_bkjd,rtol=0.,atol=1.e-10)and abs(p.prob.sum()-1.)<1.e-8
 return p.prob.to_numpy()/p.prob.sum()
def time_prior(grid):
 if len(grid)==len(GRID)and np.array_equal(grid,GRID):return clock()
 return np.full(len(grid),1./len(grid))
def template(x):
 a,b,_=profile()
 return np.interp(x,a,b,left=0.,right=0.)
def c6():
 data=channels((E,6))[0]
 data['SAP']=data.pop('strict')
 return data
def add_transit(data,t0,s=1.,amp=1.):
 return {k:(t,y-s*amp*REFERENCE[k]*template(t-t0))for k,(t,y)in data.items()}
def coeff(w,x,y):
 # Normal equations for intercept and linear slope, returning two regression
 # coefficients per trial, without materializing a matrix of projection rows.
 a=w.sum(axis=1);b=(w*x).sum(axis=1);c=(w*x*x).sum(axis=1)
 p=(w*y).sum(axis=1);q=(w*x*y).sum(axis=1)
 den=np.maximum(a*c-b*b,1.e-9)
 return ((c*p-b*q)/den)[:,None],((a*q-b*p)/den)[:,None]
def scatter(resid,w):
 # Row-wise robust absolute residual scale about the fitted line. Masked
 # exposures are sorted last. At least 8 per side are required below.
 v=np.where(w,np.abs(resid),np.inf)
 j=np.maximum(w.sum(axis=1)-1,0);i=np.arange(len(j))
 v.sort(axis=1)
 return .7413*(v[i,j//2]+v[i,(j+1)//2])
def project(t,f,grid):
 t=np.asarray(t,dtype=float);f=np.asarray(f,dtype=float)
 assert len(t)>500 and np.all(np.diff(t)>.95*EXPOSURE)
 sig=max(8.,mad(np.diff(f)[np.diff(t)<1.5*EXPOSURE])/np.sqrt(2.))
 _,_,area=profile();b=.55
 indices=np.arange(int(np.ceil(2*b/EXPOSURE))+3)
 result=[]
 for j in range(0,len(grid),768):
  u=grid[j:j+768];ids=np.searchsorted(t,u-b)[:,None]+indices
  ok=ids<len(t);ids=np.minimum(ids,len(t)-1)
  x=t[ids]-u[:,None];y=f[ids]
  ok&=abs(x)<b
  core=(abs(x)<.101)&ok
  h=template(x)*ok
  wing=ok&~core
  use=wing.copy()
  for i in range(2):
   a,s=coeff(use,x,y);r=y-a-s*x
   noise=np.maximum(sig,scatter(r,use))
   use=wing&(abs(r)<5.*noise[:,None])
  w=use|core
  # Re-fitting a line with the transit template included is equivalent to
  # subtracting the linear projections from both template and data.
  a,s=coeff(w,x,h);v=(h-a-s*x)*w
  norm=np.maximum((v*v).sum(axis=1),1.e-12)
  a,s=coeff(w,x,y);r=(a+s*x-y)*w
  amp=(v*r).sum(axis=1)/norm;err=noise/np.sqrt(norm)
  support=h.sum(axis=1)*EXPOSURE/area
  illum=h>.20
  valid=(support>=.59)&(illum.sum(axis=1)>=4)&((use&(x<0)).sum(axis=1)>=8)&((use&(x>0)).sum(axis=1)>=8)
  valid&=np.isfinite(err)
  # Center mismatch and fraction of linear score contributed by any one
  # cadence, calculated on the actual local sampling pattern.
  mis=np.sqrt((((r-v*amp[:,None])*core)**2).sum(axis=1)/np.maximum(1,core.sum(axis=1)-1))/noise
  share=np.max(abs(v*r),axis=1)/np.maximum(1.e-5,abs(amp)*norm)
  result.append(np.array([amp,err,valid,support,mis,share,noise]))
 amp,err,ok,support,mis,share,noise=np.column_stack(result)
 ok=ok.astype(bool)
 if ok.sum()<.1*len(grid):raise ValueError('less than 10% trial coverage')
 z0=amp[ok]/err[ok]
 scale=max(1.,mad(z0))
 # A centered local signal with broad wings gets a campaign-wide uncertainty
 # penalty. Do not recenter z or tune the windows on the test exposures.
 z=np.where(ok,amp/(err*scale),0.)
 return NS(d=amp,sd=err*scale,z=z,ok=ok,support=support,mis=mis,share=share,noise=noise,scale=float(scale),sigma=float(sig))
def per_source(scores,j):
 return {tag:{'z':float(s.z[j]),'valid':bool(s.ok[j]),'support':float(s.support[j]),'depth':float(s.d[j]),'error':float(s.sd[j])if s.ok[j]else None,
   'mismatch':float(s.mis[j])if s.ok[j]else None,'max_share':float(s.share[j])if s.ok[j]else None}for tag,s in scores.items()}
def signed(scores,grid,sign):
 p=time_prior(grid)
 a=[scores[k]for k in RED[:3]]
 valid=np.all([q.ok for q in a],axis=0)
 z=np.stack([sign*q.z for q in a])
 consensus=np.median(z,axis=0);d=np.stack([sign*q.d/REFERENCE[tag]for q,tag in zip(a,RED)])
 # A familywise reference bound under a symmetric t(20) marginal tail model.
 # Three correlated signals, at least two over threshold, hence a 3/2 factor.
 family=np.minimum(1.,1.5*len(grid)*student.sf(consensus,20))
 # A signed location alternative with a seven-point depth prior for each
 # light curve. Median log evidence avoids double counting the same photons.
 loglr=[]
 for tag,u in zip(RED,a):
  test=(sign*u.d[:,None]-REFERENCE[tag]*DEPTH)/u.sd[:,None]
  ll=10.5*(np.log1p(u.z[:,None]**2/20.)-np.log1p(test**2/20.))
  loglr.append(logsumexp(ll+np.log(PRIOR),axis=1))
 score=np.median(loglr,axis=0)
 # At ineligible epochs the observation is uninformative. Keep their prior
 # mass in the campaign-average diagnostic instead of redistributing it.
 l=np.log(p)+np.where(valid,score,0.)
 integrated=logsumexp(l)
 pdc=scores['PDC']
 fit=np.stack([(u.mis<=2.2)&(u.share<=.50)for u in a])
 compat=(d>.5)&(d<1.60)&fit
 good=valid&(z.min(axis=0)>=3.)&(compat.sum(axis=0)>=2)&(d.min(axis=0)>.23)&(d.max(axis=0)<2.0)
 good&=(~pdc.ok)|(sign*pdc.z>=1.)
 passed=good&(family<.001)&(l>=2.3)&(integrated>=3.)
 def report(j):
  return dict(center=float(grid[j]),j=int(j),median_z=float(consensus[j]),family_ref=float(family[j]),
     log_weighted=float(l[j]),passes=bool(passed[j]),compatible=bool(good[j]),values=per_source(scores,j))
 def rank(m):
  ids=np.flatnonzero(m)
  return int(ids[np.argmax(l[ids])])if len(ids)else None
 j=rank(passed)
 if j is None:j=rank(good)
 if j is None:j=rank(valid)
 if j is None:raise ValueError('no common trial')
 selected=report(j)
 extra=rank(passed&(abs(grid-grid[j])>1.))
 further=report(extra)if extra is not None else None
 peaks=find_peaks(np.where(valid,consensus,-1.e9),distance=int(np.ceil(.3/STEP)))[0]
 peaks=peaks[np.argsort(-consensus[peaks])[:5]]
 return dict(sign=int(sign),n=int(valid.sum()),coverage=float(p@valid),integrated=float(integrated),passes=bool(passed.any()),
  count_groups=int(np.sum(np.diff(np.r_[False,passed].astype(int))==1)),selected=selected,further=further,top=[report(k)for k in peaks])
def scan(data,grid=GRID):
 scores={tag:project(*data[tag],grid)for tag in RED}
 return scores,{s:signed(scores,grid,s)for s in (1,-1)}
def brief(result):
 q=result['selected'];return dict(sign=result['sign'],pass_gate=result['passes'],coverage=result['coverage'],integrated=result['integrated'],
  t=q['center'],z=q['median_z'],ref=q['family_ref'],weighted=q['log_weighted'],characteristic=q['compatible'],
  **{s:q['values'][s]['z']for s in RED})
if __name__=='__main__':
 manifest();a=c6();scores,result=scan(a,DEV)
 print('Campaign 6 only',[(k,round(v.sigma),round(v.scale,3))for k,v in scores.items()])
 for sign,v in result.items():
  print(brief(v))
  print([(round(q['center'],3),round(q['median_z'],2),q['compatible'])for q in v['top']])
