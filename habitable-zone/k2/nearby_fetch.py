"""Fetch only the K2 discovery visits selected by the nearby-star split."""
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
import io,csv,json,sys,time,concurrent.futures,gzip
from collections import Counter
from astropy.io import fits
import numpy as np
from acquire import A,D,sha,stamp,session,write,product
from search import series
from continuation_plan import csv_bytes
from everest_prefix import prefix,url

OUT=D/'nearby';STORE=A/'nearby'
SPLIT='61de7b7001fa8ffc7629c58d17604bd7bc65faa5c763a5dea431bf328191c2e6'
@lru_cache()
def roster():
 b=(OUT/'split.json').read_bytes()
 if sha(b)!=SPLIT:raise ValueError('wrong assignment')
 m=json.loads(b)
 if any(sha((OUT/k).read_bytes())!=v for k,v in m['hashes'].items()):raise ValueError('roster changed')
 result={}
 for a in csv.DictReader((OUT/'sample.csv').open()):
  for key in ('epic','tid'):a[key]=int(a[key])
  for key in 'r mass t lum mag prv prg pmg pem pmin pmax dur_h depth1 snr1'.split():a[key]=float(a[key])
  for key in ('train','test','camps'):a[key]=tuple(map(int,a[key].split()))
  c=a['camps'][0];expected={10:102,11:112}.get(c,c)
  if a['train']!=(expected,)or expected in a['test']or expected in (101,111):raise ValueError('non-discovery visit')
  result[a['epic']]=SimpleNamespace(**a,control='',known='False',origin='GCNS')
 if len(result)!=m['n']:raise ValueError('duplicate target')
 return result

def request(u,fc,c):
 cap=(700000 if c in (1,14,15) else 460800)if fc else 500000
 headers={'Accept-Encoding':'identity'}
 if fc:headers['Range']=f'bytes=0-{cap-1}'
 with session().get(u,headers=headers,stream=True,timeout=(12,50))as response:
  if response.status_code==404:return None
  response.raise_for_status()
  if fc and response.status_code==206 and not response.headers['Content-Range'].startswith('bytes 0-'):raise ValueError('bad prefix')
  b=response.raw.read(cap)
 if fc:
  from phase_ranges import limits,chunk
  _,h,start,width,n=limits(b)
  nbytes=start+((width*n+int(h['PCOUNT'])+2879)//2880)*2880
  if not start<nbytes<=1200000:raise ValueError('unexpected FITS length')
  if nbytes>len(b):b+=chunk(u,len(b),nbytes)
  return prefix(b)
 if len(b)==cap or not b.startswith(b'BJD - 2454833, Corrected Flux'):raise ValueError('bad K2SFF file')
 return b

def get(e,c,fc):
 star=roster()[e]
 if c not in star.train or c in star.test:raise ValueError('reserved visit')
 u=url(e,c)if fc else 'https://archive.stsci.edu/hlsps/'+product(e,c)
 label='FCOR'if fc else'SFF'
 p=STORE/(f'{e}_{c}.npz'if fc else f'{e}_{c}.txt.gz');m=p.with_suffix('.json')
 if m.is_file():
  q=json.loads(m.read_bytes())
  if q['epic']!=e or q['camp']!=c or q['url']!=u or q['split']!=SPLIT or q['label']!=label:raise ValueError('wrong receipt')
  if q['status']=='available'and sha(p.read_bytes())!=q['cache']:raise ValueError('cache changed')
  return p,q
 b=request(u,fc,c)
 q=dict(epic=e,camp=c,label=label,url=u,split=SPLIT,utc=stamp(),sha256='',size=0,n=0,status='HTTP_404')
 if b is not None:
  q.update(sha256=sha(b),size=len(b))
  if fc:
   with fits.open(io.BytesIO(b),memmap=False)as h:
    a,d=h[0].header,h[1].header
    if int(a['KEPLERID'])!=e or int(a['CAMPAIGN'])!=c or d['TIMESYS']!='TDB' or d['BJDREFI']!=2454833:raise ValueError('archive mismatch '+str((e,c,a.get('KEPLERID'),a.get('CAMPAIGN'))))
    z=h[1].data;t=z['TIME'].astype(float);y=z['FCOR'].astype(float);flags=z['QUALITY'].astype(np.int32)
    keep=np.isfinite(t)&np.isfinite(y)&(y>0);t=t[keep];y=y[keep];flags=flags[keep];q['n']=len(t)
    if len(t)<=250:q['status']='insufficient_positive_flux'
    elif np.any(np.diff(t)<=0):q['status']='nonmonotone_time'
    else:
     w=io.BytesIO();np.savez_compressed(w,t=t,f=y,q=flags);cached=w.getvalue();q['status']='available'
  else:
   arr=series(b)
   if arr is None:q['status']='insufficient_positive_flux'
   else:
    q.update(status='available',n=len(arr[0]));cached=gzip.compress(b,compresslevel=3,mtime=0)
  if q['status']=='available':q['cache']=sha(cached);write(p,cached)
 write(m,(json.dumps(q)+'\n').encode())
 return p,q
def source(e,c):return get(e,c,True)
def curves(e):
 for c in roster()[e].train:
  p,q=source(e,c)
  if q['status']!='available':raise ValueError('No FCOR visit')
  with np.load(p,allow_pickle=False)as z:
   k=(z['q']&1130799)==0;t=z['t'][k];y=z['f'][k]
   yield c,t,(y/np.median(y)-1.)*1e6,q
def sff(r):
 for c in r.train:
  p,q=get(r.epic,c,False)
  if q['status']!='available':continue
  yield c,*series(gzip.decompress(p.read_bytes())),q
def fetch_one(args):
 for i in range(3):
  try:return get(*args)[1]
  except Exception:
   if i==2:raise
   time.sleep(i+1)
def fetch():
 jobs=[(e,c,mode)for e,r in roster().items()for c in r.train for mode in (True,False)];tot=Counter();start=time.monotonic()
 ledgers={'FCOR':[],'SFF':[]}
 with concurrent.futures.ThreadPoolExecutor(max_workers=2)as p:
  for i,a in enumerate(p.map(fetch_one,jobs),1):
   tot[(a['label'],a['status'])]+=1
   ledgers[a['label']].append({k:a[k]for k in ('epic','camp','sha256','size','n','status','url')})
   if i in (1,4,10,len(jobs)) or i%40==0:print(stamp(),i,len(jobs),dict(tot),round(time.monotonic()-start,2),'s',flush=True)
 for label,entries in ledgers.items():
  b=csv_bytes(entries);f=OUT/('receipts.csv' if label=='FCOR' else 'sff_receipts.csv')
  if f.exists():
   if b!=f.read_bytes():raise ValueError('source receipt changed')
  else:write(f,b)
  print(label,sha(b),sum(r['size']for r in entries),'bytes',flush=True)
if __name__=='__main__':fetch()
