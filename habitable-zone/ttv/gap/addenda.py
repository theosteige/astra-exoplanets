"""Additional aggregate metadata to check model shifts, orientation and published clocks."""
from context import *
def summary():
 q=paths();f=json.loads((D/'near.json').read_text());m={v['KIC']:v for v in read(D/'metadata.csv')}
 parents={m[k]['source_id']:k for k in q};hosts=list(parents)
 for k in q:
  for s in f[k]:
   if (s['sep']<=14. and s['dG']<10.5)or s['kind']in ('ECL','EP','PLANETARY_TRANSIT'):parents[s['id']]=k
 for v in read(D/'links.csv'):
  if v['KIC']in q:parents[m[v['peer']]['source_id']]=v['KIC']
 result={}
 fields=[
  ('vari_eclipsing_binary','source_id,frequency,frequency_error,reference_time,derived_primary_ecl_duration,derived_primary_ecl_depth,derived_secondary_ecl_depth'),
  ('vari_rotation_modulation','source_id,best_rotation_period,best_rotation_period_error,best_rotation_period_fap'),
  ('vari_planetary_transit','source_id,transit_period,transit_depth,transit_duration'),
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
def extra():
 url='https://archive.stsci.edu/missions/kepler/ffi_footprints/morc_2_ra_dec_4_seasons.txt'
 fetch('static/corners.txt',url,cap=400000)
 for i in [1,2]:
  a={'-source':'J/AJ/158/75/table'+str(i),'-out':'**','-out.max':500}
  name='static/ullman'+str(i)+'.tsv';b=fetch(name,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',a,cap=400000)
  if not b or b'#ERROR'in b:continue
  rows=read(D/name);print('matches',len(rows),[(v['KIC'],v.get('Teff'))for v in rows if v['KIC']in paths()],flush=True)
def fresh():
 import numpy as np
 from guards import distance
 p=D/'../../astra-exoplanets/habitable-zone/frontier/stars.csv.gz'
 v=[r for r in read(p)if r['tier']!='check'];assert len(v)==14718
 m=read(D/'metadata.csv')
 arr=lambda t:[float(t[z]or 0.)for z in ['ra','dec','pmra','pmdec']]
 x=np.asarray([arr(t)for t in v]);y=np.asarray([arr(t)for t in m])
 d=distance(y,x);ids=set(r['source_id']for r in v)
 assert not {r[k]for r in m for k in ('source_id','GaiaDR3')}&ids
 assert min(d)>400.
 print('new guards',len(v),'min separation',min(d))
 save(D/'latest.json',dict(source='PROJECT/astra-exoplanets/habitable-zone/frontier/stars.csv.gz',sha256=digest(p.read_bytes()),tier='all except check',minimum=float(min(d)),guarded=len(v),subjects=len(m)))
if __name__=='__main__':
 if sys.argv[1]=='fresh':fresh()
 if sys.argv[1]=='extra':extra()
 if sys.argv[1]=='summary':summary()
