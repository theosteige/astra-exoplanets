"""Public Gaia DR3 non-single-star metadata only, without time series."""
from prep import get
from urllib.parse import urlencode
import sys,csv,io
def query(epic,gaia,table,release=3):
 stmt=f'select * from gaiadr{release}.{table} where source_id={int(gaia)}'
 for root in ['https://gea.esac.esa.int/tap-server/tap/sync?']:
  key=('dr4_' if release==4 else '')+table
  url=root+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=stmt))
  b=get(f'records/{int(epic)}/{key}.csv',url,retries=2)
  if not b:continue
  if b'source_id' not in b.splitlines()[0] or b.lstrip().startswith(b'<'):raise ValueError('Invalid TAP response')
  a=list(csv.DictReader(io.StringIO(b.decode())))
  if len(a)==0:print(table,0,flush=True);return []
  print(key,len(a),{k:v for k,v in a[0].items()if v and k not in ('corr_vec','solution_id')and not k.endswith('_error')},flush=True)
  return a
if __name__=='__main__':
 for t in ['nss_two_body_orbit','nss_acceleration_astro','binary_masses','astrophysical_parameters']:query(*sys.argv[1:3],t)

 if '--dr4'in sys.argv:
  for t in ['nss_two_body_orbit','nss_acceleration_astro','nss_multiple_orbits','nss_masses']:query(*sys.argv[1:3],t,release=4)
