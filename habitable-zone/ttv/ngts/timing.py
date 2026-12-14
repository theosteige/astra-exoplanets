"""Convert the release's HJD(UTC) to BJD(TDB). No online ephemeris downloads."""
import numpy as np
from astropy.time import Time
from astropy.coordinates import get_body_barycentric,solar_system_ephemeris
from astropy.utils import iers
from astropy.constants import au,c
iers.conf.auto_download=False
LT=float(au.value/c.value/86400.)
BASE=2457000.
def correction(t,ra,dec):
 # Heliocentric arrival time already includes the observer's projected path
 # to the Sun. Barycentric minus heliocentric is the projected Sun position
 # relative to the barycenter, independent of observatory to this accuracy.
 a,b=np.radians([ra,dec])
 n=np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
 with solar_system_ephemeris.set('builtin'):
  s=get_body_barycentric('sun',t.tdb).xyz.to_value('au')
 return (t.tdb.jd-t.utc.jd)+(n@s)*LT
def to_bjd(hjd,ra,dec):
 assert np.isfinite(hjd).all()and np.min(hjd)>2457200 and np.max(hjd)<2458300
 # A quarter-day grid is adequate for smooth terms. Include leap-day
 # boundaries in the grid and compare sparse exact evaluations below.
 grid=np.arange(np.floor(hjd.min())-1.,np.ceil(hjd.max())+1.5,.25)
 dt=correction(Time(grid,format='jd',scale='utc'),float(ra),float(dec))
 shift=np.interp(hjd,grid,dt)
 select=np.unique(np.linspace(0,len(hjd)-1,201,dtype=int))
 known=correction(Time(hjd[select],format='jd',scale='utc'),float(ra),float(dec))
 error=86400.*np.max(abs(known-shift[select]))
 assert error<.05 and np.all((shift*86400.>57.)&(shift*86400.<79.))
 return (hjd-BASE)+shift,dict(low_sec=float(shift.min()*86400.),high_sec=float(shift.max()*86400.),max_grid_error_sec=float(error),convention='HJD(UTC) to BJD(TDB) minus 2457000')
def test():
 # Compare with the independent astropy observatory light_travel_time
 # difference after synthesizing heliocentric arrival times.
 from astropy.coordinates import EarthLocation,SkyCoord
 import astropy.units as u
 site=EarthLocation.from_geodetic(-70.4042,-24.6272,2635.)
 tm=Time([2457298.6234,2457500.84,2457753.69,2457812.54,2458205.55],format='jd',scale='utc',location=site)
 results=[]
 for ra,dec in [(20.,-30.),(100.,-65.),(350.,-20.),(190.,-5.)]:
  obj=SkyCoord(ra*u.deg,dec*u.deg)
  h=tm.utc.jd+tm.light_travel_time(obj,kind='heliocentric').to_value('d')
  b=tm.tdb.jd+tm.light_travel_time(obj,kind='barycentric').to_value('d')
  actual,diag=to_bjd(h,ra,dec)
  err=(actual-(b-BASE))*86400.
  assert np.max(abs(err))<.025
  results.append(dict(ra=ra,dec=dec,model=diag,max_diff_seconds=float(np.max(abs(err)))))
 return results
if __name__=='__main__':print(test())
