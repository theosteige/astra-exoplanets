"""Acquire only the predeclared ground CSVs and TESS S75 from the SPECULOOS-3 lock."""
from freeze_spec import S,L,T,digest,verify,write
import hashlib,json,time,requests
from concurrent.futures import ThreadPoolExecutor
import test_batch as t,lock_batch as lb
from common import now
GROUND=S/'inputs/ground'
def check():
 m=verify()
 assert digest(L)=='e501a6269ef8e18677c982ecccb6436eba9718d9682075bdee626169aab4a95e' and now()>m['utc']
 t.BASE=S/'inputs'
 return {'targets':{(T,75)},'sha256':digest(L),'utc':m['utc']}
def files():
 return [s for s in json.loads((S/'abstract.json').read_bytes())['files']if s['key'].startswith('lc_') and s['key'].endswith('.csv')]
def one(f):
 name=f['key'];assert '/'not in name
 p=GROUND/name
 url=f['links']['self'];assert url.startswith('https://zenodo.org/api/records/10842634/files/')
 urls=[url,'https://zenodo.org/records/10842634/files/'+name+'?download=1',url]
 for k,u in enumerate(urls):
  try:
   if p.exists():b=p.read_bytes()
   else:
    z=requests.get(u,timeout=(12,45));z.raise_for_status();b=z.content
   assert len(b)==f['size'] and 'md5:'+hashlib.md5(b).hexdigest()==f['checksum']
   if not p.exists():
    p.write_bytes(b)
    p.with_suffix('.json').write_text(json.dumps(dict(utc=now(),file=name,url=u,bytes=len(b),md5=f['checksum'],sha256=digest(p)),indent=2)+'\n')
   r=json.loads(p.with_suffix('.json').read_bytes());assert r['sha256']==digest(p)
   return r
  except Exception as exc:
   print(name,k,str(exc)[:140],flush=True)
   if k==len(urls)-1:raise
   time.sleep(1+2*k)
def run():
 d=check();stars,visits=lb.schedule();GROUND.mkdir(parents=True,exist_ok=True)
 print('verified',d['sha256'],d['utc'],'first read',now(),flush=True)
 print('S75',t.one((T,75),d,stars,visits),flush=True)
 with ThreadPoolExecutor(2)as pool:
  rows=[]
  for r in pool.map(one,files()):
   assert r['utc']>d['utc']
   rows.append(r);print(len(rows),r['file'],flush=True)
 write(S/'ground_sources.csv',rows)
 assert len(rows)==len(files())
if __name__=='__main__':run()
