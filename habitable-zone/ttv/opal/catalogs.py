"""Additional aggregate metadata to check model shifts, orientation and published clocks."""
from scene import *
def summary():
 q=[t["KIC"]for t in read(D/"vet.csv")if not t["flags"]];f=json.loads((D/'near.json').read_text());m={v['KIC']:v for v in read(D/'metadata.csv')}
 parents={m[k]['source_id']:k for k in q};hosts=list(parents)
 for k in q:
  for s in f[k]:
   if (s['sep']<=14. and s['dG']<10.5)or s['class4']in ('ECL','EP','PLANETARY_TRANSIT'):parents[s['source_id']]=k
 for v in read(D/'vet.csv'):
  if v['KIC']in q and v['peer']:parents[m[v['peer']]['source_id']]=v['KIC']
 result={}
 fields=[
  ('vari_eclipsing_binary','source_id,frequency'),
  ('vari_rotation_modulation','source_id,best_rotation_period,best_rotation_period_error,best_rotation_period_fap'),
  ('vari_planetary_transit','source_id,transit_period'),
  ('gaia_exoplanet_candidates','source_id,solution_type,known_system,gaia_candidate_id,gaia_confirmed_id'),
  ('gaia_source','source_id,rv_nb_transits,rv_assumed_sb2,rv_renormalised_gof,rv_invalid_reason,has_systemic_rv')
 ]
 for tab,cols in fields:
  sel=hosts if tab in ('gaia_source','vari_rotation_modulation')else list(parents)
  success=[];found=[];result[tab]=dict(requested=sel,success=success,rows=found)
  for i in range(0,len(sel),62):
   batch=sel[i:i+62]
   sql=f"SELECT TOP 500 {cols} FROM gaiadr4.{tab} WHERE source_id IN ("+','.join(batch)+')'
   resp=tap(tab+'_'+str(i),sql)
   if resp is None:continue
   assert len(resp)<500 and set(r['source_id']for r in resp)<=set(batch)
   success.extend(batch)
   for t in resp:found.append(dict(t,KIC=parents[t['source_id']],primary=t['source_id']in hosts))
  print(tab,'checked',len(success),'of',len(sel),'found',len(found),'primaries',sum(r['primary']for r in found),flush=True)
 save(D/'gaia_lookup.json',result)
if __name__=='__main__':summary()
