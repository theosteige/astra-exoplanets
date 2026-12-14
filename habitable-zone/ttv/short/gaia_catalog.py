"""External public catalog solutions. No epoch or time-series values."""
from design import *
import metadata_fetch as m
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
def query(tag,sql):
 m.P=D/'gaia_catalog';m.P.mkdir(exist_ok=True)
 data=m.fetch(tag+'.csv',TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),cap=1500000)
 if not data or data.lstrip().startswith(b'<'):return None
 return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
def schema():
 for tag in ('vari_eclipsing_binary','vari_rotation_modulation','vari_planetary_transit','gaia_exoplanet_candidates'):
  sql=f"SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='gaiadr4.{tag}'"
  q=query(tag+'_fields',sql)
  print(tag,[v['column_name']for v in q][:40]if q else q,flush=True)
def ap():
 ids=[x['dr4']for x in rows(D/'roster.csv')];out=[]
 fields=['teff_gspphot','radius_gspphot','mass_gspphot','radius_flame','mass_flame','lum_flame']
 cols='source_id,'+','.join(v+suffix for v in fields for suffix in ('','_lower','_upper'))
 for i in range(0,len(ids),45):
  batch=ids[i:i+45]
  sql=f"SELECT {cols} FROM gaiadr4.ap_xp WHERE source_id IN ("+','.join(batch)+')'
  q=query('ap_'+str(i),sql)
  if q is None:continue
  assert set(r['source_id']for r in q)<=set(batch);out.extend(q)
 print('ap',len(out),'of',len(ids),'GSPP',sum(bool(v['teff_gspphot'])for v in out),'R',sum(bool(v['radius_gspphot'])for v in out),flush=True)
 if out:save(D/'stellar.csv',out)
if __name__=='__main__':
 schema();ap()
