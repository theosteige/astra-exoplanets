"""Fetch the second look at K2 discovery data. No access to test products."""
from functools import lru_cache
from types import SimpleNamespace
from pathlib import Path
import concurrent.futures as cf
import csv,io,json,gzip
import numpy as np
from astropy.io import fits
from acquire import sha,LOCK,D,A,stamp,write,sample,session
from optics_plan import ROOT,pin,csv_bytes
from search import raw
from check_products import address
from everest_prefix import url
from nearby_fetch import request
import everest_fetch,pdc
PIN='aabf7ac61c9bf5aa1cc8e7bb3c3e63a5a7bb7ba9d2d2726351b8fa85e6bc950e'
STORE=A/'optics'
@lru_cache()
def roster():
 b=(ROOT/'split.json').read_bytes()
 if sha(b)!=PIN:raise ValueError('different discovery assignment')
 m=json.loads(b);assert m['parent']==LOCK
 for name,h in m['metadata'].items():assert sha((ROOT/name).read_bytes())==h
 out={}
 for v in csv.DictReader((ROOT/'sample.csv').open()):
  e=int(v['epic']);s=sample()[e]
  if tuple(map(int,v['train'].split()))!=s.train or tuple(map(int,v['test'].split()))!=s.test or s.tid!=v['tid']:raise ValueError('campaign mismatch')
  if not s.control and not s.test:raise ValueError('missing test campaign')
  r=SimpleNamespace(**vars(s))
  for key in 'r mass t lum prv prg pmg pem dur_h'.split():setattr(r,key,float(v[key]))
  r.kind=v['kind'];r.instruments=v['instruments']
  r.pmin=max(1.75,.79*r.prv);r.pmax=min(146 if len(r.train)>1 else 77,r.pem*1.21)
  out[e]=r
 return out

def source(e,c,tag):
 if e not in roster()or c not in roster()[e].train or c in sample()[e].test:raise ValueError('protected visit')
 if tag=='PDC'and e in pdc.pdc_sample():
  x,q=pdc.load(e,c)
  return x,dict(url=q['url'],sha256=q['sha256'],size=q['size'])
 if tag=='FCOR'and e in everest_fetch.roster():
  path,q=everest_fetch.source(e,c)
  with np.load(path,allow_pickle=False)as z:data=dict(TIME=z['t'],FCOR=z['f'],QUALITY=z['q'])
  return data,dict(url=q['url'],sha256=q['sha256'],size=q.get('size',q.get('bytes')))
 assert tag in ('PDC','FCOR')
 u=address(e,c,'mast')if tag=='PDC'else url(e,c)
 file=STORE/f'{e}_{c}_{tag}.gz';meta=file.with_suffix('.json')
 if file.exists()and meta.exists():
  q=json.loads(meta.read_bytes());b=gzip.decompress(file.read_bytes());assert q['sha256']==sha(b)and q['url']==u and q['lock']==PIN
 else:
  if tag=='PDC':
   with session().get(u,timeout=(12,45))as z:z.raise_for_status();b=z.content
  else:b=request(u,True,c)
  if b is None or len(b)>1500000 or not b.startswith(b'SIMPLE'):raise ValueError(str((e,c,tag)))
  q=dict(sha256=sha(b),url=u,size=len(b),lock=PIN,utc=stamp())
  write(file,gzip.compress(b,compresslevel=2,mtime=0));write(meta,(json.dumps(q,indent=2)+'\n').encode())
 with fits.open(io.BytesIO(b),memmap=False)as h:
  a,d=h[0].header,h[1].header
  assert int(a['KEPLERID'])==e and int(a['CAMPAIGN'])==c
  assert d['BJDREFI']==2454833 and d['TIMESYS']=='TDB'
  keys=['TIME','FCOR','QUALITY']if tag=='FCOR'else pdc.COLUMNS
  data={k:h[1].data[k].copy()for k in keys}
 return data,{k:q[k]for k in ('url','sha256','size')}

def data(e):
 r=roster()[e];result={};ledger=[]
 for c,t,y,q in raw(r):
  assert c in r.train and c not in sample()[e].test
  camp={'K2SFF':(t,y)}
  ledger.append(dict(epic=e,campaign=c,source='K2SFF',n=len(t),**{k:q[k]for k in ('url','sha256','size')}))
  for tag in ('FCOR','PDC'):
   values,m=source(e,c,tag)
   tt=values['TIME'].astype(float)
   f=values['FCOR'if tag=='FCOR'else'PDCSAP_FLUX'].astype(float)
   flags=values['QUALITY'if tag=='FCOR'else'SAP_QUALITY'].astype(int)
   k=np.isfinite(tt)&np.isfinite(f)&(f>0)&((flags&1130799)==0)
   if k.sum()>220:
    assert min(np.diff(tt[k]))>0
    camp[tag]=(tt[k],(f[k]/np.median(f[k])-1.)*1e6)
   ledger.append(dict(epic=e,campaign=c,source=tag,n=int(k.sum()),**m))
  result[c]=camp
 if tuple(result)!=r.train:raise ValueError('missing campaigns')
 return result,ledger

@lru_cache()
def records():
 rows={}
 for x in csv.DictReader((ROOT/'receipts.csv').open()):
  rows.setdefault(int(x['epic']),[]).append(x)
 return rows
def read(e):
 obs,ledger=data(e)
 assert csv_bytes(ledger)==csv_bytes(records()[e])
 return obs
def fetch():
 rows=[]
 def work(e):return data(e)[1]
 with cf.ThreadPoolExecutor(max_workers=2)as pool:
  for batch in pool.map(work,roster()):
   print(batch[0]['epic'],len(batch),min(x['n']for x in batch),flush=True)
   rows.extend(batch)
 assert len(rows)==3*sum(len(s.train)for s in roster().values())
 pin(ROOT/'receipts.csv',csv_bytes(rows));print(sha((ROOT/'receipts.csv').read_bytes()),len(rows),flush=True)
if __name__=='__main__':fetch()
