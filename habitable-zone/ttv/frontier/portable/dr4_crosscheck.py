"""A smaller catalog projection for endpoints that may time out. No epochs."""
from color_catalog import *
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
def query(k):
 f=Z/'prior'/str(k);f.mkdir(parents=True,exist_ok=True);metadata.P=f
 a=pd.read_csv(Z/'neighbors.csv.gz',dtype={'dr4':str})
 x=a[a.KIC==k].iloc[0]
 d=pd.read_csv(Z/'cone'/(x.cone+'.csv'),dtype={'source_id':str})
 dist=2*np.arcsin(np.linalg.norm(xyz(d.ra,d.dec)-xyz([x._RA3],[x._DE3]),axis=1)*.5)*206264.806
 g=d[dist<=20.];assert x.dr4 in set(g.source_id)
 pred=','.join(g.source_id)
 for tab in ['gaia_exoplanet_candidates','vari_rotation_modulation','vari_eclipsing_binary','vari_planetary_transit']:
  sql=f'SELECT TOP 100 source_id,source_id AS repeated_id FROM gaiadr4.{tab} WHERE source_id IN ({pred})'
  b=fetch(tab+'_ids.csv',TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
  if b:print(tab,b[:220],flush=True)
  elif not b:
   sql=f'SELECT TOP 10 source_id,source_id AS repeated_id FROM gaiadr4.{tab} WHERE source_id={x.dr4}'
   b=fetch(tab+'_primary.csv',TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
   if b:print(tab,'primary',b[:180],flush=True)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):query(k)
