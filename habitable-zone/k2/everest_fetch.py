"""Download only the EVEREST light-curve HDUs for the frozen discovery subset."""
from everest_plan import *
from everest_prefix import prefix,url
from astropy.io import fits
import numpy as np
from collections import Counter
SPLIT='4b77dea45c5b3fc1bf0c3f0fa79f8d06ab0ae54927c0c5dc130d8b3686906ef8'
@lru_cache()
def roster():
 m=(OUT/'split.json').read_bytes();a=sample();assert sha(m)==SPLIT
 q=json.loads(m);assert q['parent']==LOCK and q['sample']==sha((OUT/'sample.csv').read_bytes())
 d={}
 for r in csv.DictReader((OUT/'sample.csv').open()):
  e=int(r['epic']);assert tuple(map(int,r['train'].split()))==a[e].train and tuple(map(int,r['test'].split()))==a[e].test
  s=SimpleNamespace(**vars(a[e]))
  for k in ('r','mass','t','lum','prv','prg','pmg','pem','dur_h','snr1'):setattr(s,k,float(r[k]))
  s.pmin=max(1.7,s.prv*.82);s.pmax=min(s.pem*1.23,140. if len(s.train)>1 else 75.)
  d[e]=s
 return d
def source(e,c):
 if c not in roster()[e].train:raise ValueError('protected campaign')
 p=A/'everest_light'/f'{e}_{c}.npz';m=p.with_suffix('.json')
 if p.is_file()and m.is_file():
  q=json.loads(m.read_bytes())
  assert q['epic']==e and q['camp']==c and q['split']==SPLIT and sha(p.read_bytes())==q['npz']
  return p,q
 u=url(e,c);p0=A/f'everest_prefix/{e}_c{c}.fits.gz';p1=A/f'checks/{e}/ever_{c}.fits'
 if p0.exists():b=prefix(gzip.decompress(p0.read_bytes()))
 elif p1.exists():b=prefix(p1.open('rb').read(700000))
 else:
  cap=700000 if c==1 else 460800
  with session().get(u,headers={'Range':f'bytes=0-{cap-1}','Accept-Encoding':'identity'},stream=True,timeout=(12,45))as r:
   if r.status_code==404:
    write(p.with_suffix('.absent'),(json.dumps(dict(epic=e,camp=c,split=SPLIT,url=u,http=404,utc=stamp()))+'\n').encode())
   r.raise_for_status()
   if r.status_code==206:assert r.headers['Content-Range'].startswith('bytes 0-')
   b=prefix(r.raw.read(cap))
 with fits.open(io.BytesIO(b),memmap=False)as h:
  a,d=h[0].header,h[1].header
  if a.get('KEPLERID'):assert int(a['KEPLERID'])==e
  if a.get('CAMPAIGN'):assert int(a['CAMPAIGN'])==c
  assert d['BJDREFI']==2454833 and d['TIMESYS']=='TDB'
  z=h[1].data;t=z['TIME'].astype(float);f=z['FCOR'].astype(float);q=z['QUALITY'].astype(np.int32)
  good=np.isfinite(t)&np.isfinite(f)&(f>0);t=t[good];f=f[good];q=q[good]
  assert len(t)>250 and min(np.diff(t))>0
  s=io.BytesIO();np.savez_compressed(s,t=t,f=f,q=q)
 info=dict(epic=e,camp=c,split=SPLIT,url=u,size=len(b),sha256=sha(b),npz=sha(s.getvalue()),n=len(t),utc=stamp())
 write(p,s.getvalue());write(m,(json.dumps(info)+'\n').encode())
 return p,info
def curves(e):
 for c in roster()[e].train:
  p,m=source(e,c)
  with np.load(p,allow_pickle=False)as h:
   keep=(h['q']&1130799)==0;t=h['t'][keep];f=h['f'][keep]
   yield c,t,(f/np.median(f)-1.)*1e6,m
def fetch(i=0,n=1500):
 a=list(roster().values())[i:n]
 seq=[(r.epic,c)for r in a for c in r.train];start=time.monotonic()
 success=0
 for j,(e,c)in enumerate(seq,1):
  try:
   p,m=source(e,c);success+=1
  except Exception as ex:print('ERROR',e,c,repr(ex)[:145],flush=True)
  if j<4 or j%30==0 or j==len(seq):print(stamp(),j,len(seq),success,round(time.monotonic()-start,1),'s',flush=True)
def audit():
 w=io.StringIO();z=csv.writer(w,lineterminator='\n');z.writerow(['epic','camp','sha256','bytes','n','url'])
 for r in roster().values():
  for c in r.train:
   f=A/'everest_light'/f'{r.epic}_{c}.absent'
   if f.is_file()and not f.with_suffix('.npz').exists():
    q=json.loads(f.read_bytes());assert q['epic']==r.epic and q['camp']==c and q['split']==SPLIT and q['http']==404
    z.writerow([r.epic,c,'',0,0,q['url']]);continue
   p,q=source(r.epic,c);z.writerow([r.epic,c,q['sha256'],q['size'],q['n'],q['url']])
 f=OUT/'inputs.csv';b=w.getvalue().encode()
 if f.exists():assert f.read_bytes()==b
 else:write(f,b)
 print(sha(b))
if __name__=='__main__':
 if sys.argv[1]=='fetch':fetch(*map(int,sys.argv[2:]))
 elif sys.argv[1]=='audit':audit()
