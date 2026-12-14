"""Offline synthetic FITS boundary and HTTP rejection tests. No network import."""
from header_reader import *
E='85612f0fe36296836901beacd5ebcac0'
def fixture(diff=None):
 allowed={};data=[];p=0
 def make(words,blocks):
  nonlocal p
  cards=[]
  for key,value in words.items():
   val=('T' if value else 'F')if type(value)is bool else repr(value)
   cards.append((f'{key:<8}= {val:>20}').ljust(80))
  cards+=['COMMENT unrelated'.ljust(80)]*(blocks*36-1-len(cards));cards+=['END'.ljust(80)]
  buf=''.join(cards).encode('ascii')
  assert len(buf)==blocks*BLOCK
  for i in range(0,len(buf),BLOCK):allowed[p]=buf[i:i+BLOCK];p+=BLOCK
 make(dict(SIMPLE=True,BITPIX=8,NAXIS=0,EXTEND=True,NEXTEND=2,KEPLERID=1212121,QUARTER=15,CHANNEL=10,MODULE=4,OUTPUT=2,DATA_REL=25,OBSMODE='long cadence'),2)
 words=dict(XTENSION='BINTABLE',BITPIX=8,NAXIS=2,NAXIS1=100,NAXIS2=3197,PCOUNT=0,GCOUNT=1,EXTNAME='LIGHTCURVE',KEPLERID=1212121)
 if diff:words.update(diff)
 make(words,4);data.append((p,p+112*BLOCK));p+=112*BLOCK
 make(dict(XTENSION='IMAGE',BITPIX=32,NAXIS=2,NAXIS1=7,NAXIS2=5,PCOUNT=0,GCOUNT=1,EXTNAME='APERTURE',KEPLERID=1212121,CTYPE1P='RAWX    ',CTYPE2P='RAWY',CRPIX1P=1.,CRPIX2P=1.,CRVAL1P=500,CRVAL2P=204,CDELT1P=1,CDELT2P=1.),2)
 data.append((p,p+BLOCK));p+=BLOCK
 return dict(KIC='1212121',q='15',etag=E,key='kepler/public/lightcurves/0012/001212121/kplr001212121-2012345678901_llc.fits',bytes=p),allowed,data
class Fake:
 def __init__(self,bad=None,diff=None):
  self.row,self.allow,self.data=fixture(diff);self.bad=bad;self.requests=[];self.reads=[]
 def get(self,url,headers,timeout,allow_redirects,stream):
  assert stream and not allow_redirects and url==BASE+self.row['key']and headers['If-Match']=='"'+E+'"'
  assert headers['Accept-Encoding']=='identity'
  a,b=map(int,headers['Range'][6:].split('-'));assert b-a+1==BLOCK
  assert a in self.allow and not any(a<e and b>=s for s,e in self.data)
  self.a=a;self.requests.append(a)
  self.status_code=200 if self.bad=='status'else 206
  self.headers={'Content-Range':f'bytes {a}-{b}/{self.row["bytes"]}','Content-Length':str(BLOCK),'ETag':'"'+E+'"'}
  if self.bad:self.headers[self.bad]='invalid'
  self.raw=self;return self
 def read(self,n,decode_content):
  assert n==BLOCK and not decode_content
  self.reads.append(self.a)
  if self.bad=='short':return b'X'
  return self.allow[self.a]
 def __enter__(self):return self
 def __exit__(self,*args):pass
def prove():
 assert __debug__
 f=Fake();q=inspect(f.row,f)
 assert f.requests==f.reads==sorted(f.allow)
 assert q['headers'][1]['data_bytes']==319700
 assert q['headers'][2]['keywords']['CRVAL2P']==204
 assert [(u['stop'],u['padded_data_stop'])for u in q['headers'][1:]]==f.data
 for err in ('status','Content-Range','Content-Length','Content-Encoding','Transfer-Encoding','ETag','short'):
  a=Fake(err)
  try:inspect(a.row,a);raise AssertionError('unrejected '+err)
  except ValueError:assert a.reads==([0]if err=='short'else[])
 for diff in [dict(PCOUNT=1),dict(BITPIX=16),dict(GCOUNT=2),dict(NAXIS=3),dict(NAXIS2=10000),dict(EXTNAME='WRONG'),dict(KEPLERID=2121)]:
  a=Fake(diff=diff)
  try:inspect(a.row,a);raise AssertionError('unrejected header')
  except ValueError:assert max(a.reads)<a.data[0][0]
 for off in (-BLOCK,BLOCK):
  a=Fake();a.row['bytes']+=off
  try:inspect(a.row,a);raise AssertionError('unrejected boundary')
  except ValueError:pass
 q['blocks'][2]['end']+=BLOCK
 try:verify(f.row,**{'h':q['headers'],'receipts':q['blocks']});raise AssertionError('unrejected receipt')
 except ValueError:pass
 return dict(header_bytes=len(f.allow)*BLOCK,payload_bytes=0,excluded_bytes=sum(e-s for s,e in f.data),requested_offsets=f.requests,blocked_http=7,blocked_fits=9,blocked_receipt=1)
if __name__=='__main__':print(prove())
