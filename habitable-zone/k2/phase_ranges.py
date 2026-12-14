"""Byte-ranged K2 PDC/EVEREST checks that exclude reserved intervals.

Only complete, explicitly listed discovery products can enter this function.
For blocked light curves, do not request the rows of the withheld interval.
Conservatively exclude more than ten cadences of padding on both sides.
"""
from phase_select import *
from check_products import address
from astropy.io import fits
import numpy as np
PINS='35b6aa03803f8e21ec9747ad168678fcf4e1d3188b9d8a4b824768aaa10004b8'
@lru_cache()
def selected():
 f=OUT/'trials.json';assert sha(f.read_bytes())==PINS
 return json.loads(f.read_bytes())
def limits(b):
 def unpack(k):
  for i in range(k,len(b),80):
   if b[i:i+8].rstrip()==b'END':
    return fits.Header.fromstring(b[k:i+80],sep=''),((i+2959)//2880)*2880
  raise ValueError('incomplete header')
 A,i=unpack(0);assert A['NAXIS']==0
 H,j=unpack(i);assert H['XTENSION']=='BINTABLE'
 return A,H,j,H['NAXIS1'],H['NAXIS2']
def chunk(u,i,j):
 with session().get(u,headers={'Range':f'bytes={i}-{j-1}','Accept-Encoding':'identity'},stream=True,timeout=(10,55))as resp:
  if resp.status_code!=206 or not resp.headers.get('Content-Range','').startswith(f'bytes {i}-{j-1}/'):raise RuntimeError('no valid byte range '+str(resp.status_code))
  b=resp.raw.read(j-i)
 if len(b)!=j-i:raise ValueError('truncated')
 return b
def product_reduced(e,kind='mast'):
 q=next(a for a in selected()if a['epic']==e)
 r=ext_sample(q['stage'])[e]
 c=q['camp'];assert c in r.train and c not in (111,101)and r.kind==q['kind']
 _,src=obtain(q['stage'],e);assert src['sha256']==q['sff_sha256']and src['first']==q['first']
 url=address(e,c,kind);blocked=r.kind=='blocked';a=q['first']+28.;b=q['first']+47.
 path=A/'phase'/f'{e}_{c}_{kind}.csv.gz';meta=path.with_suffix('.json')
 if meta.exists() and path.exists():
  record=json.loads(meta.read_bytes());out=gzip.decompress(path.read_bytes())
  assert record['sha256']==sha(out)and record['url']==url and record['locked']==PINS
 else:
  header=chunk(url,0,28800)
  a0,h,j,m,n=limits(header)
  if a0.get('KEPLERID')is not None:assert int(a0['KEPLERID'])==e
  if a0.get('CAMPAIGN')is not None:assert int(a0['CAMPAIGN'])==c
  assert h['TIMESYS']=='TDB'and int(h['BJDREFI'])==2454833
  step=float(h.get('TIMEDEL',.020433598));start=float(h.get('TSTART',0));stop=float(h.get('TSTOP',0))
  if blocked:
   if start<1000. and kind=='ever':
    # Determine an anchor only from the earliest discovery rows inside the header request.
    assert h['TTYPE1'] in ['TIME','CADN']
    raise ValueError('missing time anchor')
   assert .02038<step<.02048 and 0.<=q['first']-start<20. and abs(stop-start-n*step)<.18,(step,start,stop,n,q['first'])
   left=int(math.floor((a-start-.25)/step));right=int(math.ceil((b-start+.25)/step))
   assert 0<left<right<n and j+m*left>28800
   blocks=[(0,left),(right,n)]
  else:blocks=[(0,n)]
  mask=np.zeros(n,dtype=bool)
  # A sparse in-memory byte buffer contains zeros for all omitted rows.
  buf=bytearray(((j+m*n+2879)//2880)*2880);buf[:j]=header[:j]
  digest=[(0,j,sha(bytes(buf[:j])))]
  for lo,hi in blocks:
   x=j+lo*m;y=j+hi*m
   blob=chunk(url,x,y);buf[x:y]=blob
   digest.append((x,y,sha(blob)));mask[lo:hi]=True
  with fits.open(io.BytesIO(buf),memmap=False)as z:
   s=z[1].data[mask]
   t=s['TIME'].astype(float)
   if blocked:assert not ((t>=a)&(t<b)).any()
   f=s['PDCSAP_FLUX'if kind=='mast'else'FCOR'].astype(float)
   flag=s['SAP_QUALITY'if kind=='mast'else'QUALITY'].astype(int)
   good=np.isfinite(t)&np.isfinite(f)&(f>0)
   out=io.StringIO();np.savetxt(out,np.column_stack((t[good],f[good],flag[good])),delimiter=',',fmt=['%.17g','%.17g','%d'])
   out=out.getvalue().encode()
  record=dict(epic=e,camp=c,kind=kind,locked=PINS,utc=stamp(),url=url,sha256=sha(out),segments_sha256=digest,n_kept=int(good.sum()),omitted_rows=n-int(mask.sum()))
  write(path,gzip.compress(out,mtime=0));write(meta,(json.dumps(record,indent=1)+'\n').encode())
 t,y,flags=np.loadtxt(io.BytesIO(out),delimiter=',',unpack=True)
 if blocked:assert not ((t>=a)&(t<b)).any()
 return t,y,flags.astype(int),record
if __name__=='__main__':
 done=set()
 for entry in selected():
  e=entry['epic']
  if e in done:continue
  done.add(e)
  for kind in sys.argv[1:]or ['mast']:
   try:t,y,q,m=product_reduced(e,kind)
   except Exception as err:print('failed',e,kind,repr(err)[:180],flush=True);continue
   print(e,kind,len(t),m['omitted_rows'],flush=True)
