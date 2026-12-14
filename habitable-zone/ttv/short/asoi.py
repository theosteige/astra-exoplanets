"""Static alias cross-check of Gaia's published orbital candidate. No individual epochs."""
from gaia_catalog import *
def solve():
 known=read(D/'gaia_lookup.json')['gaia_exoplanet_candidates']['rows']
 for rec in known:
  k=rec['KIC'];tid=rec['source_id']
  for tab in ['nss_two_body_orbit','nss_two_body_orbit_supp','nss_orbital_alternative']:
   sql=f'SELECT TOP 30 source_id,period,period_error FROM gaiadr4.{tab} WHERE source_id={tid}'
   data=query('asoi_'+k+'_'+tab,sql)
   print(k,tab,data,flush=True)
if __name__=='__main__':solve()
