"""First wave archive keys only. Fetch only the S3 ListObjectsV2 endpoint."""
from pathlib import Path
import csv,json,datetime,hashlib,sys,xml.etree.ElementTree as ET,time,re,shutil
D=Path(__file__).resolve().parent
WAVE='10118339 4735754 5597604 7917325 6104110'.split()
def fields(root):
 v=[r for r in csv.DictReader((root/'field.csv').open())if r['host'] in WAVE and r['KIC']and float(r['sep_min'])<=125]
 assert len(v)==12 and len({r['KIC'] for r in v})==12
 assert all(r['nmatch']=='1' and float(r['ks_sep'])<.5 and r['pmra']and r['pmdec']and float(r['kepmag'])>11.5 and (r['KIC']==r['host'] or float(r['sep_min'])>70)for r in v)
 return v
endpoint='https://stpubdata.s3.amazonaws.com/'
def params(k):
 mid=f'{int(k):09d}'
 return {'prefix':f'kepler/public/lightcurves/{mid[:4]}/{mid}/','list-type':'2'}
def main():
 import requests
 (D/'objects').mkdir(exist_ok=True)
 s=requests.Session()
 for r in fields(D):
  k=r['KIC'];p=D/f'objects/{k}.xml'
  if p.exists():continue
  assert shutil.disk_usage(D).free>10*2**30
  time.sleep(1.15)
  ts=datetime.datetime.now(datetime.timezone.utc).isoformat()
  x=s.get(endpoint,params=params(k),timeout=30,allow_redirects=False)
  if x.status_code!=200:
   print(k,x.status_code);time.sleep(45);sys.exit(2)
  b=x.content;root=ET.fromstring(b)
  assert root.findtext('{*}IsTruncated')=='false'and root.findtext('{*}Prefix')==params(k)['prefix']
  meta={'utc':ts,'url':endpoint,'params':params(k),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
  with p.open('xb')as f:f.write(b)
  with Path(str(p)+'.meta.json').open('x')as f:print(json.dumps(meta),file=f)
  print(k,len(b),flush=True)
if __name__=='__main__':main()
