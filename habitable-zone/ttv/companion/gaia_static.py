"""Static schema and aggregate identifiers only, no epochs, positional residuals, photometry or transit dates."""
from pathlib import Path
import hashlib,json,re,datetime,requests,csv,io
D=Path(__file__).resolve().parent/'gaia866'
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def get(tag,url,params=None,limit=45000):
 D.mkdir(exist_ok=True);p=D/(tag+'.json')
 if p.is_file():return json.loads(p.read_bytes())
 out=dict(url=url,params=params,started=utc())
 try:
  with requests.get(url,params=params,timeout=(6,14),stream=True)as response:
   out.update(status=response.status_code,ctype=response.headers.get('Content-Type',''),n=response.headers.get('Content-Length',''))
   data=io.BytesIO()
   for b in response.iter_content(3000):
    data.write(b)
    if data.tell()>limit:break
   b=data.getvalue()
   out.update(partial=len(b)>limit,sha256=hashlib.sha256(b).hexdigest(),length=len(b))
   if 'directory'in tag:
    out.update(links=re.findall(r'href=["\x27]([^"\x27]+)',b.decode(errors='ignore')),begin=b[:280].decode(errors='replace'))
   else:out.update(result=b[:12000].decode(errors='replace'))
 except Exception as e:out.update(error=repr(e)[:230])
 out.update(received=utc())
 p.write_text(json.dumps(out,indent=1)+'\n');return out
if __name__=='__main__':
 base='https://cdn.gea.esac.esa.int/Gaia/gdr4/'
 for suffix in ['', 'Non_single_stars/', 'Variability/']:
  v=get('directory_'+suffix.strip('/'),base+suffix,limit=120000)
  print(suffix,v.get('status'),v.get('links',[])[:32],flush=True)
 for tag,url in [('ESA','https://gea.esac.esa.int/tap-server/tap/sync'),('AIP','https://gaia.aip.de/tap/sync'),('ARI','https://gaia.ari.uni-heidelberg.de/tap/sync')]:
  q='SELECT TOP 10 source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE(290.12221,43.08540,0.0006))'
  v=get(tag,url,dict(REQUEST='doQuery',FORMAT='csv',LANG='ADQL',QUERY=q));print(tag,v.get('status'),v.get('result','')[:155],flush=True)
