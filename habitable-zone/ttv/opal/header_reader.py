"""Strict Kepler DR25 FITS structural-header reader. Never perform a full-object GET.

Only request one header block at a time. Use primary NAXIS=0 and strict fixed-width
binary table assumptions. Never use a data byte to locate the next header.
"""
import datetime,hashlib,math,re
from urllib.parse import quote
BLOCK=2880
BASE='https://stpubdata.s3.amazonaws.com/'
COMMON='BITPIX NAXIS NAXIS1 NAXIS2 PCOUNT GCOUNT EXTNAME XTENSION KEPLERID'
FIELDS=[frozenset((COMMON+' SIMPLE EXTEND NEXTEND QUARTER CHANNEL MODULE OUTPUT DATA_REL OBSMODE SEASON').split()),
        frozenset(COMMON.split()),
        frozenset((COMMON+' CTYPE1P CTYPE2P CRVAL1P CRVAL2P CRPIX1P CRPIX2P CDELT1P CDELT2P').split())]
def require(condition,msg):
 if not condition:raise ValueError(msg)
def digest(data):return hashlib.sha256(data).hexdigest()
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def parse(text):
 text=text.decode('ascii').split('/',1)[0].strip()
 if text.startswith("'"):
  require(text.endswith("'")and text.count("'")==2,'bad FITS string')
  return text[1:-1].strip()
 if text in ('T','F'):return text=='T'
 if re.fullmatch(r'[+-]?[0-9]+',text):return int(text)
 require(re.fullmatch(r'[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[DE][+-]?[0-9]+)?',text),'bad FITS number')
 x=float(text.replace('D','E'));require(math.isfinite(x),'non-finite');return x
def take(row,session,start,stage,receipts):
 size=int(row['bytes']);end=start+BLOCK-1
 require(start%BLOCK==0 and 0<=start<=end<size and size%BLOCK==0,'block bounds')
 etag='"'+row['etag']+'"'
 headers={'Range':f'bytes={start}-{end}','Accept-Encoding':'identity','If-Match':etag}
 url=BASE+quote(row['key'],safe='/')
 with session.get(url,headers=headers,timeout=(7,24),allow_redirects=False,stream=True)as r:
  h=r.headers
  require(r.status_code==206,'non-206 response')
  require(h.get('Content-Range')==f'bytes {start}-{end}/{size}','content-range')
  require(h.get('Content-Length')==str(BLOCK),'content-length')
  require(h.get('Content-Encoding','identity')=='identity'and not h.get('Transfer-Encoding'),'body encoding')
  require(h.get('ETag')==etag,'etag')
  b=r.raw.read(BLOCK,decode_content=False);require(len(b)==BLOCK,'short block')
 receipts.append(dict(hdu=stage,start=start,end=end,status=206,sha256=digest(b)))
 return b
def hdu(row,session,offset,stage,receipts):
 # A FITS header occupies a whole number of blocks and END must be a complete card.
 d={};start=offset
 for n in range([5,16,6][stage]):
  b=take(row,session,offset,stage,receipts);offset+=BLOCK
  require(all(32<=c<=126 for c in b),'non-header characters')
  if n==0:require(b[:10]==(b'SIMPLE  = 'if stage==0 else b'XTENSION= '),'initial card')
  for i in range(0,BLOCK,80):
   key=b[i:i+8].decode('ascii').rstrip()
   if key=='END':
    require(b[i+3:]==b' '*(BLOCK-i-3),'END padding')
    return dict(start=start,stop=offset,keywords=d)
   if key in FIELDS[stage]:
    require(b[i+8:i+10]==b'= ' and key not in d,'duplicate/invalid keyword')
    d[key]=parse(b[i+10:i+80])
 raise ValueError('header block limit')
def dimensions(seg,size,row,i):
 d=seg['keywords'];a=seg['stop'];k=int(row['KIC'])
 def integer(field,lo,hi):
  z=d[field];require(type(z)is int and lo<=z<=hi,field);return z
 if i==0:
  require(d['SIMPLE']is True and d['EXTEND']is True,'primary type')
  for key,expected in [('BITPIX',8),('NAXIS',0),('NEXTEND',2),('DATA_REL',25),('KEPLERID',k),('QUARTER',int(row['q']))]:
   integer(key,expected,expected)
  require(d['OBSMODE']=='long cadence','cadence')
  integer('MODULE',2,24);integer('OUTPUT',1,4);integer('CHANNEL',1,84)
  n=0
 else:
  integer('KEPLERID',k,k)
  integer('NAXIS',2,2);integer('PCOUNT',0,0);integer('GCOUNT',1,1)
  if i==1:
   require(d['XTENSION']=='BINTABLE' and d['EXTNAME']=='LIGHTCURVE','LC extension')
   integer('BITPIX',8,8)
   n=integer('NAXIS1',40,500)*integer('NAXIS2',20,6000)
  else:
   require(d['XTENSION']=='IMAGE' and d['EXTNAME']=='APERTURE','mask extension')
   integer('BITPIX',32,32)
   n=4*integer('NAXIS1',1,200)*integer('NAXIS2',1,200)
   for j,wcs in [(1,'RAWX'),(2,'RAWY')]:
    require(d[f'CTYPE{j}P']==wcs and d[f'CRPIX{j}P']==d[f'CDELT{j}P']==1,'raw physical WCS')
    v=d[f'CRVAL{j}P'];require(v==int(v) and 0<=v<=1200,'noninteger pixel')
 b=a+((n+BLOCK-1)//BLOCK)*BLOCK
 require((i<2 and b+BLOCK<=size)or(i==2 and b==size),'unexpected HDU length')
 seg.update(data_bytes=n,padded_data_stop=b)
 return b
def inspect(row,session):
 k=int(row['KIC']);q=int(row['q']);size=int(row['bytes'])
 mid=str(k).zfill(9);prefix=f'kepler/public/lightcurves/{mid[:4]}/{mid}/kplr{mid}-'
 require(0<k<100000000 and 1<=q<=17 and size%BLOCK==0 and size>5*BLOCK,'bad row')
 require(re.fullmatch(re.escape(prefix)+r'[0-9]{13}_llc\.fits',row['key']),'unexpected key')
 require(re.fullmatch('[0-9a-f]{32}(?:-[0-9]+)?',row['etag']),'bad tag')
 receipts=[];h=[];p=0
 for i in range(3):
  seg=hdu(row,session,p,i,receipts);p=dimensions(seg,size,row,i);h.append(seg)
 require(p==size,'size')
 verify(row,h,receipts)
 return {'headers':h,'blocks':receipts}
def verify(row,h,receipts):
 size=int(row['bytes']);p=0;ordered=[]
 require(len(h)==3,'HDU count')
 for i,seg in enumerate(h):
  require(p==seg['start']<seg['stop']<=size and seg['stop']%BLOCK==0,'header envelope')
  require(seg['keywords'].keys()<=FIELDS[i],'unsanctioned keyword')
  old=seg.copy();p=dimensions(seg,size,row,i);require(old==seg,'boundary disagreement')
  ordered.extend((i,a,a+BLOCK-1)for a in range(seg['start'],seg['stop'],BLOCK))
 require([(u['hdu'],u['start'],u['end'])for u in receipts]==ordered,'range mismatch')
 for u in receipts:
  require(u['status']==206 and re.fullmatch('[0-9a-f]{64}',u['sha256']),'invalid block receipt')
 require(p==size,'trailing payload')
