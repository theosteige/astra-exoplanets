"""Filter NGTS quality codes symmetrically, robustly bin, and retain timing diagnostics."""
from timing import to_bjd,BASE
import numpy as np
from scipy.ndimage import median_filter
from datetime import date
from astropy.time import Time
BIN=180.
def bin_series(star,raw):
 h=raw['h'];f=raw['f'];e=raw['e'];flags=raw['q']
 start,stop=Time([star['start_day'],star['end_day']],scale='utc').jd
 good=np.isfinite(h)&np.isfinite(f)&np.isfinite(e)&(e>0)&(f!=0)&(flags==0)
 h,f,e=[v[good].astype(float,copy=True)for v in (h,f,e)]
 if not len(h)>1000:raise ValueError('not enough valid points')
 assert np.all((h>start-2.)&(h<stop+3.)) and np.all(np.diff(h)>=0.)
 # Suppress duplicated timestamps, keeping the first sorted valid sample.
 uni=np.r_[True,np.diff(h)>2.e-7]
 dup=int((~uni).sum())
 if dup>len(h)*.03:raise ValueError('unexpected duplication')
 h,f,e=h[uni],f[uni],e[uni]
 t,clock=to_bjd(h,float(star['ra']),float(star['dec']))
 # Typical per-point scale from adjacent increments. Discard isolated
 # excursions equally above and below the local 13-sample median.
 delta=np.diff(f)[np.diff(h)<24./86400.]
 if len(delta)<500:raise ValueError('no normal-cadence pairs')
 s=1.4826022*np.median(abs(delta-np.median(delta)))/2**.5
 assert s>0 and np.isfinite(s)
 emed=float(np.median(e));scale=np.clip(e/emed,.50,8.)
 fmed=float(np.median(f));assert fmed>0
 keep=abs(f-median_filter(f,size=13,mode='nearest'))<7.0*s*np.maximum(1.,scale)
 nr=int((~keep).sum());f,t,scale=f[keep],t[keep],scale[keep]
 w=1./scale**2
 ix=np.r_[0,np.flatnonzero(np.diff(np.floor(t*86400./BIN))!=0)+1]
 agg=lambda v:np.add.reduceat(v,ix)
 n=np.diff(np.r_[ix,len(f)]);info=agg(w)
 assert np.all(n<=32)
 t0=agg(w*t)/info;mean=agg(w*f)/info
 keep=n>=3
 tm=t0[keep];obs=n[keep]
 # The reducer saves fluxes with a transparent reference unit per star.
 # Do not remove nights, trends, positive excursions or astrophysical transits.
 data=dict(t=tm.astype('<f8'),f=(1.e6*(mean[keep]/fmed-1.)).astype('<f4'),s=(1.e6*s/fmed/np.sqrt(info[keep])).astype('<f4'),n=obs.astype('u1'))
 assert len(tm)>90 and np.all(np.diff(tm)>0) and np.all(np.isfinite(data['f']))
 nights=np.unique(np.floor(tm))
 summary=dict(valid=int(good.sum()),dupes=dup,rejected=nr,days=len(nights),n=int(len(tm)),obs=int(obs.sum()),bin_sec=BIN,reference_adu_per_s=fmed,sigma_adu_per_s=float(s),input_error=emed,cadence_sec=float(np.median(np.diff(h))*86400.),first=float(tm.min()),last=float(tm.max()),span=float(np.ptp(tm)),clock=clock)
 return data,summary
def artificial():
 # A deterministic injection in both signs, including neutral test nights.
 star=dict(ra='106.3',dec='-54.',start_day='2016-01-01',end_day='2016-02-01')
 rng=np.random.default_rng(42);t=np.concatenate([2457389.55+i+np.arange(1860)*13./86400. for i in range(8)])
 p=600.*(1.+rng.normal(0.,.002,size=len(t)));w=np.bincount(np.zeros(len(t),int))
 q=np.zeros(len(t),int);q[::47]=4;z=np.abs(((t-2457389.69+.5)%1)-.5)<.025
 v=[]
 for sg in (-1,1):
  d,g=bin_series(star,dict(h=t,f=p+sg*z*6.,e=np.ones(len(t)),q=q))
  inner=np.abs(((d['t']-389.69+.5)%1)-.5)<.017
  delta=float(np.median(d['f'][inner])-np.median(d['f'][~inner]))
  assert 9300.<sg*delta<10700.
  v.append(dict(sign=sg,ppm=delta,retained=g['obs']))
 return v
if __name__=='__main__':print(artificial())
