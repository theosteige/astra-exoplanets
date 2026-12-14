"""Estimate source associations using only public astrometric and stellar summary solutions."""
from propose import *
import metadata_fetch as m
def dr4_ids():
 data=json.loads((D/'cones.json').read_text());assert len(data)==100
 target=list(rows(D/'metadata.csv'))
 return {s['KIC']:next((r for r in data[s['KIC']]if r['source_id']=='2101486923385239808'),data[s['KIC']][0])for s in target}
def tap(tag,sql):
 m.P=D/'field'
 u='https://gea.esac.esa.int/tap-server/tap/sync'
 b=m.fetch(tag+'.csv',u,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),cap=1_000_000)
 if b and b.lstrip()[0:1]!=b'<':return list(rows(m.P/(tag+'.csv')))
def ap():
 ids=[v['source_id']for v in dr4_ids().values()];assert len(set(ids))==100
 fields=['teff_gspphot','radius_gspphot','mass_gspphot','radius_flame','mass_flame','lum_flame']
 cols='source_id,'+','.join(v+suffix for v in fields for suffix in ('','_lower','_upper'))
 for i in range(0,len(ids),36):
  batch=ids[i:i+36]
  sql=f"SELECT {cols} FROM gaiadr4.ap_xp WHERE source_id IN ("+','.join(batch)+')'
  q=tap('ap_'+str(i),sql)
  if q is not None:print('A/P',len(q),'of',len(batch))
 fields='source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak'
 for i in range(0,len(ids),40):
  batch=ids[i:i+40]
  sql=f"SELECT {fields} FROM gaiadr3.gaia_source WHERE source_id IN ("+','.join(batch)+')'
  q=tap('dr3_'+str(i),sql)
  if q is not None:print('Cross',len(q),'of',len(batch))
if __name__=='__main__':ap()
