"""Download K2SFF training subsets. Never open external archives or separate tests."""
import json, csv, gzip, hashlib, sys, time
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
from functools import lru_cache
from acquire import A,D,LOCK,sha,write,session,product,stamp

LOCKS = {
 'blocked':'e3aae334315e43c9a83ee3e4124c89498dbe2eb84776749ce2ceea51fc1bb76e',
 'external':'9e0ac56404267d724c5763010558582276489fffc0dc71a98493bf6c554c951b',
}
@lru_cache()
def ext_sample(stage):
 d=D/stage
 data=(d/'split.json').read_bytes()
 assert sha(data)==LOCKS[stage]
 q=json.loads(data)
 assert q['parent_lock']==LOCK and q['split']==stage
 for k,v in q['files'].items():
  assert sha((d/k).read_bytes())==v
 rows={}
 for dct in csv.DictReader((d/'sample.csv').open()):
  for name in 'camp epic tid TESS'.split():dct[name]=int(dct[name])
  for name in 'r mass t lum mag prv prg pmg pem pmin pmax dur_h depth1 snr1'.split():dct[name]=float(dct[name])
  dct['train']=(int(dct['train']),)
  dct['control']=''
  r=SimpleNamespace(**dct)
  assert r.train[0] not in (111,101)
  if r.camp==11:assert r.train==(112,) and r.test=='111' and r.kind=='paired11'
  else:assert r.test==r.kind==stage
  rows[r.epic]=r
 assert len(rows)==q['n']
 return rows

def extension_product(epic,code):
 return product(epic,code)

def screen(response,blocked):
 """Use only the time field to discard blocked rows. Save SHA-256 of whole response."""
 h=hashlib.sha256();out=bytearray();first=None;excluded=0;total=0;rows=0
 buf=b''
 for chunk in response.iter_content(chunk_size=4096):
  if not chunk:continue
  h.update(chunk);total+=len(chunk)
  if total>500000:raise ValueError('Unexpected file size')
  lines=(buf+chunk).split(b'\n');buf=lines.pop()
  for line in lines:
   if not out:
    if not line.startswith(b'BJD - 2454833, Corrected Flux'):raise ValueError('unexpected data product')
   elif line.strip():
    t=float(line[:line.index(b',')])
    if first is None:first=t
    if blocked and first+28<=t<first+47:excluded+=1;continue
    rows+=1
   out.extend(line+b'\n')
  del lines
 if buf.strip():
  t=float(buf[:buf.index(b',')])
  if blocked and first+28<=t<first+47:excluded+=1
  else:out.extend(buf);rows+=1
 if rows<100:raise ValueError('Sparse or interrupted observation')
 return bytes(out),dict(raw_bytes=total,raw_sha256=h.hexdigest(),first=first,n_train=rows,n_excluded=excluded)

class NoCoverage(ValueError):pass

def obtain(stage,epic):
 r=ext_sample(stage)[epic];code=r.train[0]
 p=A/stage/f'{epic}_c{code}.txt.gz';side=p.with_suffix('.json')
 missing=side.with_suffix('.missing')
 if missing.exists():raise NoCoverage('no reserved coverage')
 if p.is_file() and side.is_file():
  q=json.loads(side.read_text());b=gzip.decompress(p.read_bytes())
  assert q['lock']==LOCKS[stage] and sha(b)==q['sha256']
  return b,q
 pr=extension_product(epic,code)
 for root in ['https://archive.stsci.edu/hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/']:
  try:
   with session().get(root+pr,stream=True,timeout=(8,28))as res:
    res.raise_for_status()
    b,q=screen(res,r.kind=='blocked')
    q.update(epic=epic,url=res.url,code=code,sha256=sha(b),utc=stamp(),lock=LOCKS[stage])
   if r.kind=='blocked' and not q['n_excluded']:
    write(missing,json.dumps(q).encode())
    raise NoCoverage('no reserved coverage')
   write(p,gzip.compress(b,2,mtime=0));write(side,json.dumps(q).encode())
   return b,q
  except NoCoverage:raise
  except Exception as er:err=repr(er)
 raise RuntimeError(err[:240])

def run(stage,start,stop,jobs=2):
 s=ext_sample(stage);a=list(s)[start:stop];t=time.monotonic()
 print(stamp(),stage,LOCKS[stage],len(a),flush=True)
 def one(e):
  try:return len(obtain(stage,e)[0])
  except Exception as er:print('error',e,s[e].train,str(er)[:180],flush=True);return 0
 good=bad=size=0
 with ThreadPoolExecutor(jobs)as pool:
  for i,n in enumerate(pool.map(one,a),1):
   good+=bool(n);bad+=not n;size+=n
   if i<5 or i%100==0 or i==len(a):print(stamp(),i,good,bad,round(size/1e6,2),'MB',round(time.monotonic()-t,1),'s',flush=True)
def recover(stage,tries=2):
 s=ext_sample(stage);missing=[];errors=[]
 for r in s.values():
  c=r.train[0];side=A/stage/f'{r.epic}_c{c}.txt.json'
  if side.exists():continue
  for attempt in range(tries):
   try:obtain(stage,r.epic);print(stamp(),r.epic,'recovered',flush=True);break
   except NoCoverage:
    missing.append(json.loads(side.with_suffix('.missing').read_text()));break
   except Exception as er:print(stamp(),r.epic,'retry',repr(er)[:120],flush=True)
  else:errors.append(r.epic)
 print(stamp(),'no coverage',len(missing),'errors',errors,flush=True)
 if errors:raise RuntimeError('incomplete recovery')
 if missing:
  f=D/stage/'no_coverage.csv'
  import io
  s=io.StringIO();w=csv.DictWriter(s,['epic','code','raw_bytes','raw_sha256','first','n_train','n_excluded'],extrasaction='ignore',lineterminator='\n');w.writeheader();w.writerows(missing)
  data=s.getvalue().encode()
  if f.exists():assert data==f.read_bytes()
  else:write(f,data)
if __name__=='__main__':
 if sys.argv[1]=='recover':recover(sys.argv[2])
 else:run(sys.argv[1],*map(int,sys.argv[2:]))
