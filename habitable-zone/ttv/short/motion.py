"""Catalog proper motions only for Gaia IDs without DR4 astrometry and TIC-only counterparts."""
from design import *
def run():
 import metadata_fetch as m
 m.P=D/'field';fields=read(D/'cones.json');ids=[x[0]['source_id']for x in fields.values()if not x[0]['pmra']]
 ids+= [x['dr4']for x in read(D/'known_ids.json')if x['dr4']not in ids]
 sql='SELECT source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,ruwe,ipd_frac_multi_peak FROM gaiadr3.gaia_source WHERE source_id IN ('+','.join(ids)+')'
 b=m.fetch('prior_pm.csv','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),cap=500000)
 if not b or b.lstrip().startswith(b'<'):raise ValueError('Missing metadata')
 q=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))));print('Rows',len(q))
 for t in q:print(t['source_id'],t['pmra'],t['pmdec'],t['ruwe'])
def fields():
 gal=read(D/'cones.json');pm={t['source_id']:t for t in rows(D/'field/prior_pm.csv')}
 for k,v in gal.items():
  z=v[0];g=z['source_id']
  if not z['pmra'] and g in pm and pm[g]['pmra']:
   z.update({s:pm[g][s]for s in ['ra','dec','pmra','pmdec']});z.update(ref_epoch='2016.0',pm_from='dr3')
 return gal
if __name__=='__main__':run()
