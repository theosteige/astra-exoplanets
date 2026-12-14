"""Offline exercise of guard conditions, including denied response bodies."""
from ranges import *
import ranges
def fits_toy():
 h=fits.HDUList([fits.PrimaryHDU()])
 for name in ['LIGHTCURVE STITCHED','LIGHTCURVE Q1','LIGHTCURVE Q2','LIGHTCURVE Q3']:
  cols=[fits.Column(name=k,format='D',array=np.arange(320.))for k in ['time','cadenceno','flux','psf_flux_nova','sap_flux','sap_quality']]
  h.append(fits.BinTableHDU.from_columns(cols,name=name))
 f=io.BytesIO();h.writeto(f,checksum=True);s=f.getvalue()
 with fits.open(io.BytesIO(s))as d:
  blocked=[(v.fileinfo()['datLoc'],v.fileinfo()['datSpan'])for v in [d[1],d[3]]]
 return s,blocked
class Client:
 def __init__(self,b,blocked):self.b=b;self.blocked=blocked;self.mode='normal';self.reads=0
 def get(self,url,headers,**kw):
  self.url=url;self.raw=self;self.status_code=200 if self.mode=='200'else 206
  self.lo,self.hi=map(int,headers['Range'].split('=')[1].split('-'))
  self.headers={'Content-Range':f'bytes {self.lo}-{self.hi}/{len(self.b)}','ETag':'etag','Content-Length':str(self.hi+1-self.lo)}
  if self.mode in self.headers:self.headers[self.mode]='wrong'
  if self.mode=='gzip':self.headers['Content-Encoding']='gzip'
  return self
 def __enter__(self):return self
 def __exit__(self,*args):pass
 def read(self,n,decode_content):
  self.reads+=1
  for a,m in self.blocked:assert self.hi<a or self.lo>=a+m
  return self.b[self.lo:self.hi+1]
def run():
 b,blocked=fits_toy();client=Client(b,blocked);ranges.session=lambda:client
 data=[dict(key='demo',KIC='999',url='fixture',expected=len(b),etag='etag',quarter=q,role='train')for q in [1,3]]
 log=[];off,idx=inspect(data,False,log)
 assert set(off)=={1,3}
 for row in data:
  q=row['quarter'];raw,lo,end=off[q];a=read_hdu(raw,getbytes(row,lo,end-1,log,'Quarter',q))
  assert np.array_equal(a['FLUX'],np.arange(320.))
 n=client.reads
 for key in ['200','ETag','Content-Length','Content-Range','gzip']:
  client.mode=key
  try:getbytes(data[0],0,2879,log,'Header')
  except ValueError:pass
  else:raise AssertionError(key)
  assert n==client.reads
 print('offline guard OK',len(idx),len(log),n,'reads. Five malformed bodies rejected unread.')
if __name__=='__main__':run()
