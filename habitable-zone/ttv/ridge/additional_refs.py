"""Batch alias alternative query on the public TOI table and a static wide-companion screen."""
from public import *
m.P=D/'literature'
ids=[2,26,75,127,143,195,196,138]
numbers=','.join(table(D/'roster.csv')[i-1]['tic'] for i in ids)
query="SELECT TOP 16 tid,toi,pl_orbper FROM toi WHERE tid IN ("+numbers+")"
for f,p in [('toi_batch.csv','csv'),('toi_batch.json','json')]:
 b=m.fetch(f,'https://exoplanetarchive.ipac.caltech.edu/TAP/sync',dict(query=query,format=p))
 if b:
  print('TOI batch',b[:280]);break
m.P=D/'literature/410487558'
query="SELECT TOP 40 source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',120.02873276,-65.27844917,0.5)) AND pmra BETWEEN 43 AND 59 AND pmdec BETWEEN -280 AND -263 AND parallax BETWEEN 8.9 AND 11.9"
b=m.fetch('wide.csv','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
if b:print('wide',b[:700])
