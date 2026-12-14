"""Fetch TIC catalogue fields for the separate single-campaign sample. No TESS fluxes."""
from burst import *
from collections import Counter
def extra(rows):
 d={};z=[]
 for p in rows:
  p=Path(p);b=gzip.decompress(p.read_bytes());q=json.loads(p.with_suffix('.json').read_text())
  if sha(b)!=q['sha256']:raise ValueError(p)
  for x in json.loads(b)['data']:d[int(x['ID'])]=x
  z.append(q)
 return d,z
def fetch_tic():
 if not Path('tmp/unique.csv').exists():
  from extension_stats import estimates
  estimates()
 rows=list(csv.DictReader(open('tmp/unique.csv')))
 ids=list(dict.fromkeys(int(v['tid'])for v in rows))
 st=A/'extension';st.mkdir(exist_ok=True)
 paths=[];errs=[]
 for i in range(0,len(ids),1000):
  part=ids[i:i+1000];q=f'tic_{i//1000:02d}';p=st/f'{q}.gz'
  h=sha(','.join(map(str,part)).encode())
  if p.exists()and p.with_suffix('.json').exists():
   if json.loads(p.with_suffix('.json').read_text())['query']!=h:raise ValueError('batch ordering changed')
   paths.append(p);continue
  for retry in range(3):
   t=time.monotonic()
   try:
    b=send(part)
    write(p,gzip.compress(b,compresslevel=3,mtime=0))
    write(p.with_suffix('.json'),json.dumps(dict(url=URL[:-1],service='Mast.Catalogs.Filtered.Tic.Rows',columns=COLUMNS,query=h,sha256=sha(b),time=stamp(),n=len(json.loads(b)['data']))).encode())
    paths.append(p)
    print(stamp(),q,len(b),len(json.loads(b)['data']),round(time.monotonic()-t,1),flush=True)
    break
   except Exception as err:
    print('retry',q,str(err)[:120],flush=True);time.sleep(2.+retry)
  else:errs.append(i)
  time.sleep(.8)
 d,z=extra(paths);print('TIC rows',len(d),'of',len(ids),'errors',errs,flush=True)
if __name__=='__main__':fetch_tic()
