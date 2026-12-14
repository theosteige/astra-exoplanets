"""Static Gaia DR4 solution screens on all science stars and selected neighbors."""
from gaia_catalog import *
def run():
 fields=read(D/'cones.json');stars=rows(D/'roster.csv')
 neighbors=[];parents={}
 for r in stars:
  k=r['KIC'];v=fields[k]
  for t in v:
   if t['sep']<=10. or t['phot_variable_best_class']in ('ECL','EP','PLANETARY_TRANSIT'):
    parents[t['source_id']]=k
    if t['source_id']!=r['dr4']:neighbors.append(t['source_id'])
 host=[s['dr4']for s in stars]
 assert len(set(host))==len(host)
 result={}
 for tab,cols in [('vari_eclipsing_binary','source_id,frequency,frequency_error,reference_time,derived_primary_ecl_duration,derived_primary_ecl_depth,derived_secondary_ecl_depth'),('vari_rotation_modulation','source_id,best_rotation_period,best_rotation_period_error,best_rotation_period_fap'),('vari_planetary_transit','source_id,transit_period,transit_depth,transit_duration'),('gaia_exoplanet_candidates','source_id,solution_type,known_system,gaia_candidate_id,gaia_confirmed_id')]:
  sel=host if tab=='vari_rotation_modulation'else host+neighbors
  success=[];found=[];result[tab]=dict(requested=sel,success=success,rows=found)
  for i in range(0,len(sel),62):
   batch=sel[i:i+62]
   sql=f"SELECT TOP 500 {cols} FROM gaiadr4.{tab} WHERE source_id IN ("+','.join(batch)+')'
   resp=query(tab+'_'+str(i),sql)
   if resp is None:continue
   assert len(resp)<500 and set(r['source_id']for r in resp)<=set(batch)
   success.extend(batch)
   for t in resp:found.append(dict(t,KIC=parents[t['source_id']],primary=t['source_id']in host))
   m.save(D/'gaia_lookup.json',result)
  print(tab,'checked',len(success),'of',len(sel),'found',len(found),'primaries',sum(r['primary']for r in found),flush=True)
if __name__=='__main__':run()
