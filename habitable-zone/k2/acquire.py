"""Read public K2SFF default aperture light curves for the sealed search sample."""
import csv,os,io,sys,json,hashlib,time,datetime,threading,requests,gzip,concurrent.futures
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
LOCK='f6e8aa2b691fd69bbeb1df431d11111230fcf3826b5e1e9e338a6f5b4258346e'
D=Path('design');A=Path('archive');L=threading.local()
def sha(b):return hashlib.sha256(b).hexdigest()
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def write(p,b):
 p.parent.mkdir(exist_ok=True,parents=True)
 f=p.with_suffix(p.suffix+f'.{os.getpid()}.tmp');f.write_bytes(b);f.replace(p)
@lru_cache()
def sample():
 b=(D/'split.json').read_bytes()
 if sha(b)!=LOCK:raise RuntimeError('split changed')
 for n,v in json.loads(b)['files'].items():
  if sha((D/n).read_bytes())!=v:raise RuntimeError('source list changed')
 x={}
 for row in csv.DictReader((D/'sample.csv').open()):
  for c in ['epic','count']:row[c]=int(row[c])
  for c in ['r','mass','t','lum','prg','prv','pmg','pem','pmin','pmax','dur_h','snr1','depth1','mag']:row[c]=float(row[c])
  for c in ['train','test','all']:row[c]=tuple(map(int,row[c].split()))
  assert not set(row['train'])&set(row['test'])
  x[row['epic']]=SimpleNamespace(**row)
 return x
def product(epic,camp,ext='_llc-default-aper.txt'):
 c=f'c{camp:02d}';d=f'{epic:09d}'
 return f'k2sff/{c}/{d[:4]}00000/{d[4:]}/hlsp_k2sff_k2_lightcurve_{epic}-{c}_kepler_v1{ext}'
def session():
 if not hasattr(L,'s'):
  L.s=requests.Session()
  L.s.headers['User-Agent']='K2PhotometryStudy/1.0 archival transit analysis'
 return L.s
def paths(epic,camp,mode='train'):
 p=A/mode/f'{epic}_c{camp}.txt.gz'
 return p,p.with_suffix('.json')
def retrieve(epic,camp,mode='train',verifier=None):
 # No alternate light-curve download route may be used to open an unseen campaign.
 r=sample()[epic]
 if mode=='train':
  if camp not in r.train:raise ValueError('Reserved campaign, EPIC '+str(epic))
 elif mode=='test':
  if verifier is None or camp not in r.test or not verifier(epic,camp):raise ValueError('Forecast required')
 else:raise ValueError(mode)
 p,m=paths(epic,camp,mode)
 if p.exists()and m.exists():
  b=gzip.decompress(p.read_bytes());q=json.loads(m.read_text())
  assert sha(b)==q['sha256']and q['lock']==LOCK
  return b,q
 pr=product(epic,camp)
 for root in ['https://archive.stsci.edu/hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/']:
  try:
   response=session().get(root+pr,timeout=(10,30))
   response.raise_for_status();b=response.content
   if not b.startswith(b'BJD - 2454833, Corrected Flux')or len(b)>500000:raise ValueError(str(b[:75]))
   q=dict(epic=epic,camp=camp,mode=mode,url=response.url,size=len(b),sha256=sha(b),time=stamp(),lock=LOCK)
   write(p,gzip.compress(b,compresslevel=2,mtime=0));write(m,json.dumps(q).encode());return b,q
  except Exception as er:err=repr(er)
 raise RuntimeError(err[:150])
def fetch(item):
 try:
  b,q=retrieve(*item)
  return len(b)
 except Exception as err:
  print('error',item,str(err)[:140],flush=True);return 0
def run(start,stop,n=2):
 t=time.monotonic()
 a=list(sample().values())[start:stop]
 jobs=[(r.epic,j)for r in a for j in r.train]
 print(stamp(),LOCK,'Train campaigns',len(jobs),flush=True)
 good=bad=size=0
 with concurrent.futures.ThreadPoolExecutor(n) as pool:
  for i,b in enumerate(pool.map(fetch,jobs),1):
   good+=bool(b);bad+=not b;size+=b
   if i%50==0 or i<14 or i==len(jobs):print(stamp(),i,good,bad,round(size/1e6,2),'MB',round(time.monotonic()-t,1),'seconds',flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
