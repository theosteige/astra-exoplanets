"""Numerical feasibility examples for the 73.912-day Kepler-138 clock. No new transit epochs or flux."""
from timing_check import *
import random,sys
import numpy as np
import ttvfast
def run(count=128):
 row,u,meta=branch()
 ms=float(row['M']);f=u['P'];earth=1./332946.0487
 periods=[10.3134,13.78150,23.0923,38.230,f]
 bodies=[(.07,2.3,2.1,.43,.15),(.13,4.1,3.9,1.06,1.),(.13,4.1,3.9,4.,1.),(.13,4.1,3.9,10.,1.)]
 rng=random.Random(8745505)
 x=np.asarray([v['n']for v in meta['events']])
 w=2.*math.pi*(f/u['inner']-2.)
 X=np.column_stack((np.ones(len(x)),x,np.sin(w*x),np.cos(w*x)))
 def simulate(msys,ecc,peri,mean,steps):
  pl=[ttvfast.models.Planet(m*earth,p,e,i,0.,om,ma)for m,p,e,i,om,ma in zip(msys,periods,ecc,[90.,90.,90.,88.5,90.],peri,mean)]
  result=ttvfast.ttvfast(pl,ms,0.,periods[0]/steps,1850.)['positions']
  sample=np.asarray([t for j,t in zip(result[0],result[2])if j==4 and t>0.])
  assert len(sample)>=23 and np.all(np.diff(sample)>f*.8)
  series=sample[x-min(x)+1]
  coef=np.linalg.lstsq(X,series,rcond=None)[0]
  res=projected(x.astype(float).tolist(),series.tolist())
  return dict(rms_minutes=rms(res)*1440.,fit_minutes=math.hypot(*coef[-2:])*1440.,span_minutes=(max(res)-min(res))*1440.,days=float(coef[1]))
 out=[];quantiles=[];checks=[]
 for i in range(count):
  per=[rng.uniform(0.,360.)for _ in range(5)];mean=[rng.uniform(0.,360.)for _ in range(5)]
  extent=rng.random()
  for j,b in enumerate(bodies):
   ecc=([.020,.017,.010,.112,.12*extent]if j==0 else [.047,.041,.025,.166,.16*extent])
   z=simulate(b,ecc,per,mean,30)
   out.append(dict(seed_index=i,mass_e=b[3],ecc_x=ecc[-1],**z))
   if i<12:
    deep=simulate(b,ecc,per,mean,60)
    checks.append(dict(seed_index=i,mass_e=b[3],err_rms=abs(z['rms_minutes']-deep['rms_minutes']),err_fit=abs(z['fit_minutes']-deep['fit_minutes'])))
 for b in bodies:
  vals=[t for t in out if t['mass_e']==b[3]]
  summary={k:[float(v)for v in np.quantile([q[k]for q in vals],[.5,.95,1.])]for k in ['rms_minutes','fit_minutes','span_minutes']}
  quantiles.append(dict(mass_e=b[3],**summary))
  print('m(e), RMS median/95th/max, amplitude median/95th/max [min]',b[3],*[round(v,3)for k in ['rms_minutes','fit_minutes']for v in summary[k]],flush=True)
 stats=dict(descriptive_only=True,references=['https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-138','https://github.com/kdeck/TTVFast','https://doi.org/10.1088/0004-637X/787/2/132'],random_seed=8745505,phase_samples=count,ordering=['b','c','d','e','trial'],masses_earth=bodies,periods=periods,statistics=quantiles,cycles=x.tolist(),reported_quantiles=[.5,.95,1.],comparison=dict(delta_rms_max=max(v['err_rms']for v in checks),delta_fit_max=max(v['err_fit']for v in checks)),caveats='Synthetic initial phases only. Jacobi Keplerian initial elements are approximate. This short integration does not assess long-term stability, including secular forcing. The two high-mass cases are sensitivity illustrations. The alias hypotheses have different architectures. No fit to measured times, posterior or physical exclusion.')
 save(D/'synthetic_orbits.csv',out);save(D/'synthetic_checks.csv',checks)
 (D/'synthetic_report.json').write_text(json.dumps(stats,indent=1,allow_nan=False)+'\n')
 print(stats['comparison'])
if __name__=='__main__':run()
