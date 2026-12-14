"""Read byte-exact FITS header blocks and authorized quarter tables only."""
from pathlib import Path
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor
import sys,csv,json,gzip,hashlib,threading,math,time,io,re,shutil
import requests
from astropy.io import fits
import numpy as np
from freeze import D,verify,digest,load
H='bc67200c5660d0e5c407e4258cffb286690a4a2565dbf73673e599ec1c3c74c3'
UNIT=2880
LOC=threading.local()
def stamp():return datetime.now(timezone.utc).isoformat()
def sha(b):return hashlib.sha256(b).hexdigest()
def atomic(p,b):
 assert not p.exists();tmp=p.with_suffix(p.suffix+'.part');tmp.write_bytes(b);tmp.replace(p)
def tables():
 assert __debug__ and verify()==H
 with (D/'roster.csv').open()as f:r={int(v['KIC']):v for v in csv.DictReader(f)}
 with gzip.open(D/'roles.csv.gz','rt')as f:v=list(csv.DictReader(f))
 return r,v
def session():
 if not hasattr(LOC,'client'):
  LOC.client=requests.Session();LOC.client.headers.update({'User-Agent':'Kepler-Archive-Range-Reader/1.0'})
 return LOC.client
def getbytes(src,lo,hi,log,purpose,q=None):
 n=int(src['expected']);assert 0<=lo<=hi<n and lo%UNIT==0 and (hi+1)%UNIT==0
 assert purpose in ['Header','Quarter']
 if purpose=='Header':assert q is None and hi-lo+1==UNIT
 else:assert q==int(src['quarter']) and hi-lo+1<1300000
 h={'Range':f'bytes={lo}-{hi}','Accept-Encoding':'identity','If-Match':src['etag']}
 warnings=[]
 for trial in range(4):
  try:
   when=stamp()
   with session().get(src['url'],headers=h,stream=True,allow_redirects=False,timeout=(8.,40.))as z:
    if z.status_code in [408,429,500,502,503,504]:raise requests.ConnectionError('transient '+str(z.status_code))
    m=z.headers
    if z.status_code!=206 or z.url!=src['url'] or m.get('Content-Range')!=f'bytes {lo}-{hi}/{n}' or m.get('Content-Length')!=str(hi-lo+1) or m.get('ETag')!=src['etag'] or m.get('Content-Encoding','identity').lower()!='identity':
     raise ValueError(('nonconforming response, refused before reading',z.status_code,m.get('Content-Range'),m.get('ETag'),m.get('Content-Length')))
    b=z.raw.read(hi-lo+1,decode_content=False)
    if len(b)!=hi-lo+1:raise requests.ConnectionError('short interval')
    log.append(dict(key=src['key'],kind=purpose,q=q,lo=lo,hi=hi,status=206,requested=when,received=stamp(),sha256=sha(b),retry=warnings))
    return b
  except (requests.RequestException,OSError) as exc:
   if trial==3:raise
   warnings.append([when,type(exc).__name__]);time.sleep(1.5*(trial+1))
def header(src,start,log):
 raw=bytearray();at=start
 while True:
  if len(raw)>=UNIT*18:raise ValueError('long header')
  b=getbytes(src,at,at+UNIT-1,log,'Header')
  if not raw and not b.startswith(b'XTENSION=' if start else b'SIMPLE  ='):raise ValueError('unexpected FITS block')
  raw+=b;at+=UNIT
  if any(b[i:i+80]==b'END'.ljust(80)for i in range(0,UNIT,80)):break
 h=fits.Header.fromstring(bytes(raw),sep='')
 assert h.get('GROUPS',False)==False and h.get('GCOUNT',1)==1 and h.get('PCOUNT',0)>=0
 na=h['NAXIS'];bp=abs(h['BITPIX'])
 assert na in range(6) and bp in [8,16,32,64]
 axes=[h['NAXIS'+str(i+1)]for i in range(na)];assert all(v>=0 for v in axes)
 size=((math.prod(axes)if axes else 0)+h.get('PCOUNT',0))*(bp//8)
 end=at+UNIT*((size+UNIT-1)//UNIT)
 if end>int(src['expected']) or end<=start:raise ValueError('length mismatch')
 return h,bytes(raw),at,end
def explicit(h,src,ap):
 if h.get('XTENSION')!='BINTABLE':return None
 name=h.get('EXTNAME','').strip().upper()
 cols=[h['TTYPE'+str(i+1)].lower()for i in range(h['TFIELDS'])]
 if not {'time','flux','cadenceno'}<=set(cols):return None
 if ap:
  if name not in ['LIGHTCURVE','LIGHT CURVE','LIGHT_CURVE','']:return None
  if not {'flux1','flux7','quality'}<=set(cols):return None
  q=int(src['quarter'])
 else:
  match=re.fullmatch(r'LIGHT[ _]?CURVE[ _-]*Q(?:UARTER)?[ _-]*([0-9]{1,2})',name)
  if not match:return None
  if not {'psf_flux_nova','sap_flux','sap_quality'}<=set(cols)or 'quarter'in cols:return None
  q=int(match.group(1))
 if 'QUARTER'in h and int(h['QUARTER'])!=q:raise ValueError('contradictory quarter label')
 if h['BITPIX']!=8 or h['NAXIS']!=2 or h.get('PCOUNT',0)!=0:raise ValueError('nonstandard light curve layout')
 return q
def inspect(rows,ap,log):
 # The only reads here are the 2,880-byte FITS header blocks. The next
 # header location follows solely from the FITS standard's array geometry.
 src=rows[0];qset={int(x['quarter'])for x in rows}
 assert all(x['key']==src['key']for x in rows)and len(qset)==len(rows)
 if ap:assert len(rows)==1
 offsets={};index=[];start=0;total=int(src['expected'])
 while start<total:
  h,raw,at,end=header(src,start,log)
  if not start:
   if ap and 'QUARTER'in h:assert int(h['QUARTER'])==int(src['quarter'])
   if h.get('KEPLERID'):assert int(h['KEPLERID'])==int(src['KIC'])
   if h.get('GAIAID'):assert h['GAIAID'].split()[-1]==src['source_id']
   if 'TIMESYS'in h:assert h['TIMESYS']=='TDB'
  q=explicit(h,src,ap)
  # Restrict archived index to provenance and geometry, no flux summary keywords.
  index.append(dict(header=start,data=at,end=end,name=h.get('EXTNAME','PRIMARY'),quarter=q,header_sha256=sha(raw)))
  if q in qset:
   if q in offsets:raise ValueError('duplicate quarter table')
   offsets[q]=(raw,at,end)
  start=end
  if qset==set(offsets):break
 if qset!=set(offsets):raise ValueError(('ambiguous or unavailable',sorted(qset-set(offsets)),[(v['name'],v['quarter'])for v in index]))
 return offsets,index
def read_hdu(hraw,body):
 if b'CHECKSUM'in hraw:
  z=int(np.frombuffer(hraw+body,dtype='>u4').sum(dtype=np.uint64))
  while z>>32:z=(z>>32)+(z&0xffffffff)
  if z!=0xffffffff:raise ValueError('FITS checksum')
 primary=fits.PrimaryHDU().header.tostring().encode('ascii')
 with fits.open(io.BytesIO(primary+hraw+body),memmap=False,lazy_load_hdus=False)as f:
  assert len(f)==2
  d=f[1].data
  return {c.upper():np.array(d[c],copy=True)for c in d.names}
