"""Read just the primary and time-series HDUs of frozen discovery-only EVEREST stars."""
from acquire import *
from pdc_triage import OUT
LOCKED='9b53c5041b47315360b725f495bf98f6befdd7bc5e0ba2a294b3c1c8aaa1d4c3'
def cases():
 p=OUT/'trials.json';assert sha(p.read_bytes())==LOCKED
 return json.loads(p.read_bytes())
def url(e,c):
 d=f'{e:09d}';tag=f'c{c:02d}'
 return f'https://archive.stsci.edu/hlsps/everest/v2/{tag}/{d[:4]}00000/{d[4:]}/hlsp_everest_k2_llc_{e}-{tag}_kepler_v2.0_lc.fits'
def prefix(b):
 if not b.startswith(b'SIMPLE'):raise ValueError('unexpected response')
 def header(offset):
  cards={}
  for i in range(offset,len(b),80):
   k=b[i:i+8].decode().strip()
   if k=='END':return cards,((i+80+2879)//2880)*2880
   if k:cards[k]=b[i+10:i+30].decode().strip()
  raise ValueError('short FITS header')
 first,a=header(0);assert int(first['NAXIS'])==0
 second,d=header(a)
 assert 'BINTABLE'in second['XTENSION']and 'ARRAYS'in second['EXTNAME']
 size=int(second['NAXIS1'])*int(second['NAXIS2'])+int(second['PCOUNT'])
 end=d+((size+2879)//2880)*2880
 if end>len(b):raise ValueError('truncated time-series HDU')
 return b[:end]
def fetch(e,c):
 if c not in sample()[e].train or c not in (5,18) or e not in {a['epic']for a in cases()}:raise ValueError('not a discovery product')
 p=A/'everest_prefix'/f'{e}_c{c}.fits.gz';u=url(e,c)
 if p.exists():return gzip.decompress(p.read_bytes()),u
 existing=A/'checks'/str(e)/f'ever_{c}.fits'
 if existing.exists():b=existing.open('rb').read(700000)
 else:
  with session().get(u,stream=True,headers={'Range':'bytes=0-699999'},timeout=(8,50)) as req:
   req.raise_for_status()
   if req.status_code==206:assert req.headers['Content-Range'].startswith('bytes 0-')
   b=req.raw.read(700000)
 b=prefix(b);write(p,gzip.compress(b,compresslevel=2,mtime=0));return b,u
def get_all():
 out=[];failed=[]
 for row in cases():
  e=row['epic']
  for c in sample()[e].train:
   try:b,u=fetch(e,c)
   except Exception as er:failed.append((e,c));print('failed',e,c,repr(er)[:130],flush=True);continue
   out.append(dict(epic=e,camp=c,sha256=sha(b),prefix_bytes=len(b),url=u))
   print(e,c,len(b),flush=True)
 if not failed:
  f=OUT/'everest.csv';s=io.StringIO();w=csv.DictWriter(s,list(out[0]),lineterminator='\n');w.writeheader();w.writerows(out)
  b=s.getvalue().encode()
  if f.exists():assert b==f.read_bytes()
  else:write(f,b)
 print('obtained',len(out),'failed',failed,flush=True)
if __name__=='__main__':get_all()
