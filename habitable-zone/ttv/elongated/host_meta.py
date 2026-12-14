"""Static stellar parameters only. Use no new measurements or transit lists."""
from identity import *
def run():
 b=fetch('stellar/nea.html','https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-1792',cap=2000000)
 if b:print('overview',len(b),b.find(b'1.1200'))
 q=tap('host_schema',"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='gaiadr4.ap_xp' AND column_name LIKE '%gspphot%'")
 if q:
  keys=[v['column_name']for v in q]
  print('found',keys[:20])
  cols=['ag_gspphot','a0_gspphot','ebpminrp_gspphot','distance_gspphot','teff_gspphot','logg_gspphot','mh_gspphot','radius_gspphot','mass_gspphot','mg_gspphot']
  keep=[c+s for c in cols for s in ['','_lower','_upper']if c+s in keys]
  if keep:
   q=tap('host_ap',"SELECT source_id,"+','.join(keep)+" FROM gaiadr4.ap_xp WHERE source_id=2052211416440880384")
   print(q)
if __name__=='__main__':run()
