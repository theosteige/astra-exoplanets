"""Test the fixed TOI-5709 prediction on all released ZTF rows with catflags=0."""
from independent5709 import *
import numpy as np,pandas as pd,astropy.units as u
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
def run():
 verified()
 f=K/'ztf.csv';m=json.loads((K/'ztf.meta').read_bytes())
 assert m['sha256']==hashlib.sha256(f.read_bytes()).hexdigest() and m['freeze']==H
 dat=pd.read_csv(f)
 # MJD is mid-exposure, in UTC. Palomar, P48. Timing error from approximate site is negligible.
 times=Time(dat.mjd.to_numpy(),scale='utc',format='mjd',location=EarthLocation.from_geodetic(-116.8598*u.deg,33.3573*u.deg,1706*u.m))
 pos=SkyCoord(164.6491*u.deg,14.6236*u.deg)
 tb=(times.tdb+times.light_travel_time(pos)).jd
 def model(e,p,d,i,depth):
  d=d/24.;q=tb[:,None]-2457000.-e
  q=q-p*np.rint(q/p)
  shape=0.
  for o in (-1./3.,0,1./3.):shape+=np.clip((.5*d-abs(q+o*dat.exptime.to_numpy()[:,None]/86400.))/(d*i),0.,1.)/3.
  return np.mean(depth*shape,axis=1),np.mean(shape>0,axis=1),q
 b=json.loads((K/'main.json').read_bytes())
 keys=['t0_btjd','period_d','duration_h','ingress_fraction','depth_ppm']
 y,x,ph=model(*(b[j][2]for j in keys))
 yz,xz,_=model(*pd.read_csv(K/'posterior.csv')[keys].to_numpy().T)
 inside=abs(np.remainder(tb-2458899.969827+.5*3.38102268268616,3.38102268268616)-.5*3.38102268268616)<.9*1.90124515/24.
 mask=(dat.catflags.to_numpy()==0)&(~inside)
 dat['bjd_tdb']=tb;dat['days_from_predicted_center']=ph[:,0];dat['fixed_loss_ppm']=y;dat['predictive_loss_ppm']=yz;dat['predictive_overlap']=xz;dat['ok']=mask
 cols=['oid','expid','filtercode','bjd_tdb','days_from_predicted_center','fixed_loss_ppm','predictive_loss_ppm','predictive_overlap','ok']
 dat[cols].iloc[np.argsort(abs(ph[:,0]))[:10]].to_csv(K/'ztf_nearest.csv',index=False)
 result=dict(n=len(dat),clean=int(mask.sum()),bad=int((dat.catflags!=0).sum()),fixed_in_all=int((x>0).sum()),fixed_in_clean=int((x[mask]>0).sum()),predicted_overlap_max=float(xz[mask].max()),predicted_loss_ppm_max=float(yz[mask].max()),nearest_h=float(np.min(abs(ph[mask,0]))*24.),closest_any_h=float(np.min(abs(ph[:,0]))*24.),nominal_precision_ppm=float(np.median(dat.magerr[mask])*1e6*np.log(10)*.4),n_object=dat.oid.nunique())
 print(result,flush=True)
 (K/'ztf_results.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':run()
