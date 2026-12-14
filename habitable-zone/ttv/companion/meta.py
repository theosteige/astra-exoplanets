"""Retrieve static published catalog material only and keep byte receipts."""
from pathlib import Path
from urllib.parse import urlencode
from datetime import datetime,timezone
import requests,hashlib,json,sys
D=Path(__file__).resolve().parent
def sha(z):return hashlib.sha256(z).hexdigest()
def utc():return datetime.now(timezone.utc).isoformat()
def fetch(name,url,params=None):
 dest=D/name;receipt=D/(name+'.meta.json')
 if dest.exists():
  assert receipt.exists()and sha(dest.read_bytes())==json.loads(receipt.read_bytes())['sha256']
  return dest.read_bytes()
 assert not receipt.exists()
 u=utc()
 try:
  r=requests.get(url,params=params,timeout=(8.,30.),stream=True)
  v=bytearray()
  for z in r.iter_content(64*1024):
   v.extend(z)
   if len(v)>6_500_000:raise ValueError('catalog exceeds metadata allowance')
  v=bytes(v)
 except Exception as e:
  print(name,type(e).__name__,flush=True);return None
 m={'url':url,'params':params,'request':r.url,'received':utc(),'requested':u,'status':r.status_code,'n':len(v),'sha256':sha(v)}
 print(name,m['status'],m['n'],v[:55],flush=True)
 dest.write_bytes(v);receipt.write_text(json.dumps(m,indent=1)+'\n')
 return v
def viz(table,n,cols=None,**kw):
 params={'-source':table,'-out.max':str(n)}
 if cols:params['-out']=cols
 else:params['-out.all']='1'
 return 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',dict(params,**kw)
if __name__=='__main__':
 fetch('cds-ReadMe.txt','https://cdsarc.cds.unistra.fr/ftp/J/AJ/153/71/ReadMe')
 fetch('furlan_companions.tsv',*viz('J/AJ/153/71/companions',4200))
