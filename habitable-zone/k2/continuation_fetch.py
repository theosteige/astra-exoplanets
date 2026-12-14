"""Acquire and verify EVEREST FCOR discovery HDUs for the repeat extension."""
import concurrent.futures,io,math,json,gzip,csv,time,sys
from collections import Counter
from functools import lru_cache
from types import SimpleNamespace
import numpy as np
from astropy.io import fits
from acquire import A, LOCK, sample, write, sha, stamp, session
from continuation_plan import OUT, PRIOR, csv_bytes
from everest_prefix import prefix,url
from pathlib import Path

SPLIT='232dc3f6bc6178d61d3690a8d74a06e48736a08991d42450922e53a15ddbe24c'
STORE=A/'everest2'
@lru_cache()
def roster():
 raw=(OUT/'split.json').read_bytes()
 if sha(raw)!=SPLIT:raise ValueError('changed extension assignment')
 m=json.loads(raw)
 if m['parent']!=LOCK or any(sha((OUT/k).read_bytes())!=v for k,v in m['files'].items()):raise ValueError('invalid extension')
 out={};a=sample()
 for row in csv.DictReader((OUT/'sample.csv').open()):
  e=int(row['epic']);p=a[e];r=SimpleNamespace(**vars(p))
  if (e in PRIOR or r.known=='True' or r.control or not r.test or 16 in r.train
      or r.train!=tuple(map(int,row['train'].split())) or r.test!=tuple(map(int,row['test'].split()))):
   raise ValueError('campaign mismatch or veto')
  for k in ('r','mass','t','lum','prv','prg','pmg','pem','dur_h','snr1'):setattr(r,k,float(row[k]))
  r.pmin=max(1.7,r.prv*.82);r.pmax=min(r.pem*1.23,140. if len(r.train)>1 else 75.)
  out[e]=r
 return out

def download(e,c,u):
 # Reuse discovery prefixes already available from earlier sensitivity checks.
 p0=A/f'everest_prefix/{e}_c{c}.fits.gz';p1=A/f'checks/{e}/ever_{c}.fits'
 if p0.exists():return prefix(gzip.decompress(p0.read_bytes()))
 if p1.exists():return prefix(p1.open('rb').read(700000))
 cap=700000 if c==1 else 460800
 with session().get(u,headers={'Range':f'bytes=0-{cap-1}','Accept-Encoding':'identity'},stream=True,timeout=(12,45))as r:
  if r.status_code==404:return None
  r.raise_for_status()
  if r.status_code==206 and not r.headers['Content-Range'].startswith('bytes 0-'):raise ValueError('bad range')
  return prefix(r.raw.read(cap))

def source(e,c):
 if c not in roster()[e].train or c in sample()[e].test:raise ValueError('protected visit')
 u=url(e,c);f=STORE/f'{e}_{c}.npz';g=f.with_suffix('.json')
 if g.is_file():
  a=json.loads(g.read_bytes())
  if a['epic']!=e or a['camp']!=c or a['split']!=SPLIT or a['url']!=u:raise ValueError('bad receipt')
  if a['status']=='available'and sha(f.read_bytes())!=a['npz']:raise ValueError('changed cache')
  return f,a
 b=download(e,c,u)
 a=dict(epic=e,camp=c,url=u,split=SPLIT,utc=stamp(),sha256='',size=0,n=0,status='HTTP_404')
 if b is not None:
  a.update(sha256=sha(b),size=len(b))
  with fits.open(io.BytesIO(b),memmap=False)as h:
   m,d=h[0].header,h[1].header
   if int(m['KEPLERID'])!=e or int(m['CAMPAIGN'])!=c or d['TIMESYS']!='TDB' or d['BJDREFI']!=2454833:raise ValueError('archive mismatch')
   z=h[1].data;t=z['TIME'].astype(float);y=z['FCOR'].astype(float);q=z['QUALITY'].astype(np.int32)
   keep=np.isfinite(t)&np.isfinite(y)&(y>0);t=t[keep];y=y[keep];q=q[keep];a['n']=len(t)
   if len(t)<=250:a['status']='insufficient_positive_flux'
   elif np.any(np.diff(t)<=0):a['status']='nonmonotone_time'
   else:
    w=io.BytesIO();np.savez_compressed(w,t=t,f=y,q=q);a.update(npz=sha(w.getvalue()),status='available')
    write(f,w.getvalue())
 write(g,(json.dumps(a)+'\n').encode())
 return f,a

def curves(e):
 for c in roster()[e].train:
  file,receipt=source(e,c)
  if receipt['status']!='available':raise ValueError('unavailable visit')
  with np.load(file,allow_pickle=False)as h:
   k=(h['q']&1130799)==0;t=h['t'][k];f=h['f'][k]
  yield c,t,(f/np.median(f)-1.)*1.e6,receipt

def fetch_one(pair):
 for i in range(3):
  try:return source(*pair)[1]
  except Exception as ex:
   if i==2:raise
   time.sleep(i+1)
def fetch():
 jobs=[(r.epic,c)for r in roster().values()for c in r.train];tot=Counter();start=time.monotonic()
 entries=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2)as p:
  for i,a in enumerate(p.map(fetch_one,jobs),1):
   tot[a['status']]+=1
   entries.append({k:a[k]for k in ('epic','camp','sha256','size','n','status','url')})
   if i in (1,4,10,len(jobs)) or i%40==0:print(stamp(),i,len(jobs),dict(tot),round(time.monotonic()-start,2),'s',flush=True)
 b=csv_bytes(entries);f=OUT/'receipts.csv'
 if f.exists():
  if b!=f.read_bytes():raise ValueError('source receipts changed')
 else:write(f,b)
 print(sha(b),sum(r['size']for r in entries),'bytes',flush=True)

if __name__=='__main__':fetch()
