"""Query only the parent catalogs, with no time-series download or epoch photometry."""
import requests,json,hashlib,datetime,sys,io,csv,concurrent.futures
from pathlib import Path
from urllib.parse import urlencode,quote
def fetch(site,q,tag,addr=None):
 root=Path('coverage');root.mkdir(exist_ok=True)
 url=addr if addr else site+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC='5000',QUERY=q),quote_via=quote)
 out=root/(tag+('.json'if addr else '.csv'))
 if not out.exists():
  r=requests.get(url,timeout=(12,70));r.raise_for_status();x=r.content
  if not x.strip() or x.startswith(b'<'):raise IOError(x[:150])
  out.write_bytes(x);out.with_suffix(out.suffix+'.meta').write_text(json.dumps(dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),url=url,sha256=hashlib.sha256(x).hexdigest()),indent=1))
 else:x=out.read_bytes()
 print(tag,len(x),len(x.splitlines()),x[:92],flush=True)
def run(tic,ra,dec):
 ip='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
 es='https://archive.eso.org/tap_cat/sync'
 eo='https://archive.eso.org/tap_obs/sync'
 ko='https://koa.ipac.caltech.edu/TAP/sync'
 ma='https://mast.stsci.edu/api/v0/invoke'
 tasks=[]
 for tbl in ['superwasptimeseries','kelttimeseries','safcat.NGTS_SOURCE_CAT_V2','safcat.NGTS_SOURCE_CATALOGUE_fits_V1']:
  alt=tbl.startswith('safcat')
  a,d=('RA_NGTS','DEC_NGTS') if alt else ('ra','dec')
  tasks.append((es if alt else ip,f'SELECT TOP 1000 * FROM {tbl} WHERE {a} BETWEEN {ra-.018} AND {ra+.018} AND {d} BETWEEN {dec-.018} AND {dec+.018}',str(tic)+'_'+tbl))
 tasks.append((eo,f"SELECT TOP 3000 instrument_name,target_name,t_min,t_max,dataproduct_type,obs_id,obs_collection FROM ivoa.ObsCore WHERE 1=INTERSECTS(s_region,CIRCLE('ICRS',{ra},{dec},.007))",str(tic)+'_eso'))
 tasks.append((ko,f"SELECT TOP 2000 * FROM koa.hires WHERE ra BETWEEN {ra-.007} AND {ra+.007} AND dec BETWEEN {dec-.007} AND {dec+.007}",str(tic)+'_koa'))
 req=dict(service='Mast.Caom.Cone',params=dict(ra=ra,dec=dec,radius=.005),format='json',pagesize=3000,page=1)
 tasks.append((ma,'',str(tic)+'_mast',ma+'?'+urlencode({'request':json.dumps(req)})))
 def single(a):
  try:fetch(*a)
  except Exception as e:print(a[2],str(e)[:165],flush=True)
 with concurrent.futures.ThreadPoolExecutor(2)as ex:list(ex.map(single,tasks))
if __name__=='__main__':
 rows={int(r['tic']):r for r in csv.DictReader(open('target_list.csv'))}
 for x in sys.argv[1:]:
  h=rows[int(x)];run(int(x),float(h['ra']),float(h['dec']))
