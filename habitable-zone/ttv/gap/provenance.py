"""Independent public catalog crosschecks for WDS apparent companions and Gaia TROI aliases."""
from identity import *
def wds():
 m={v['KIC']:v for v in read(D/'metadata.csv')}
 for k in ['9266431','12256520']:
  r=m[k];a={'-source':'B/wds/wds','-out':'**','-out.max':80,'-c':r['ra']+' +'+r['dec'],'-c.rs':45}
  name='static/wds_'+k+'.tsv';b=fetch(name,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',a,cap=170000)
  if b and b'#ERROR'not in b:
   print(k,[tuple(v.get(z)for z in ('WDS','Disc','Comp','Sep1','Sep2','mag1','mag2'))for v in read(D/name)])
def schema():
 sql="SELECT table_name,column_name,description FROM TAP_SCHEMA.columns WHERE table_name IN ('gaiadr4.gaia_exoplanet_candidates','gaiadr4.vari_planetary_transit')"
 r=tap('troi_schema',sql)
 if r:
  print({n:[a['column_name']for a in r if a['table_name']==n]for n in set(a['table_name']for a in r)})
if __name__=='__main__':
 schema();wds()
