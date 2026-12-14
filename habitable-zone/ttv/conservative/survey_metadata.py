"""Object-level archive metadata only, with no measured values or exposure files."""
from pathlib import Path
import requests,hashlib,csv,io,datetime,json,gzip
D=Path(__file__).resolve().parent
def digest(b):return hashlib.sha256(b).hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=1,allow_nan=False)+'\n')
def fetch(n,url,params=None,cap=1600000):
 p=D/n;m=D/(n+'.meta.json')
 if p.is_file():
  r=json.loads(m.read_text());assert r['url']==url and r['params']==params
  b=p.read_bytes();assert digest(b)==r['sha256'];return b
 import time,shutil
 from static_margin import limit; limit()
 time.sleep(1.15)
 try:
  with requests.get(url,params=params,timeout=(7.,80.),stream=True,allow_redirects=False)as r:
   if r.status_code in (429,503):time.sleep(60.)
   r.raise_for_status()
   if r.status_code!=200:raise ValueError('response status '+str(r.status_code))
   data=io.BytesIO()
   for v in r.iter_content(64000):
    assert data.tell()+len(v)<=cap
    data.write(v)
  b=data.getvalue()
  if '/tap/'in url.lower() and b.lstrip().startswith(b'<'): raise ValueError('HTML or VOTABLE error received')
  if b'#INFO Error'in b:raise ValueError('Catalog reports error')
  p.write_bytes(b)
  save(m,dict(url=url,params=params,request=r.url,bytes=len(b),sha256=digest(b),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
  print(n,len(b),flush=True)
  return b
 except Exception as e:print('error',url,str(e)[:170],flush=True)
