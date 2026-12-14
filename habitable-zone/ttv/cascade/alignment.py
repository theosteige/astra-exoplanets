"""Static proper motion propagation."""
from catalog import *
EPOCHS=[2000.,2009.,2010.,2011.,2012.,2013.5,2016.,2017.5,2027.]
def position(a,y):
 dt=y-float(a.get('ref_epoch')or 2000.)
 return float(a['ra'])+float(a.get('pmra')or 0)*dt/3.6e6/math.cos(math.radians(float(a['dec']))),float(a['dec'])+float(a.get('pmdec')or 0)*dt/3.6e6
def sep(a,b,y):
 ra,d=position(a,y);r,e=position(b,y)
 return math.degrees(2*math.asin(math.hypot(math.sin(math.radians(d-e)/2),math.sqrt(math.cos(math.radians(d))*math.cos(math.radians(e)))*math.sin(math.radians(ra-r)/2))))*3600
