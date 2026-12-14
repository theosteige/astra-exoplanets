"""Static DR4 on neighboring directions associated with possible discovery clocks."""
from gaia_catalog import *
KEYS=[9396972,9475080,1293177,8869922,5868793]
def run():
 f=read(D/'cones.json');lookup=read(D/'gaia_lookup.json')
 ids={t['source_id']:k for k in KEYS for t in f[str(k)]}
 assert len(ids)==sum(len(f[str(k)])for k in KEYS)
 z={}
 for tab,cols in [('vari_eclipsing_binary','source_id,frequency,frequency_error,derived_primary_ecl_duration,derived_primary_ecl_depth'),('vari_planetary_transit','source_id,transit_period,transit_depth,transit_duration'),('gaia_exoplanet_candidates','source_id,solution_type,known_system,gaia_candidate_id,gaia_confirmed_id')]:
  a=lookup[tab];missing=sorted(set(ids)-set(a['success']));combined=[r for r in a['rows']if r['source_id']in ids]
  raw=query(tab+'_offaxis',f"SELECT TOP 500 {cols} FROM gaiadr4.{tab} WHERE source_id IN ("+','.join(missing)+')')if missing else []
  assert raw is not None and set(t['source_id']for t in raw)<=set(missing)
  combined+=[dict(t,KIC=ids[t['source_id']])for t in raw]
  z[tab]=dict(total_surveyed=len(ids),additional=missing,found=combined)
  print(tab,len(ids),len(missing),len(combined),flush=True)
 m.save(D/'nearby.json',z)
if __name__=='__main__':run()
