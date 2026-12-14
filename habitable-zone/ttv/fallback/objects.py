"""Inventory of archive object names and signed metadata only. No individual object access."""
from identity import *
import xml.etree.ElementTree as ET
import ast,re
DATES=['2009131105131','2009166043257','2009259160929','2009350155506','2010078095331','2010174085026','2010265121752','2010355172524','2011073133259','2011177032512','2011271113734','2012004120508','2012088054726','2012179063303','2012277125453','2013011073258','2013098041711','2013131215648']
def inventory(k):
 mid=f'{int(k):09d}';prefix=f'kepler/public/lightcurves/{mid[:4]}/{mid}/'
 b=fetch(f'objects/{mid}.xml','https://stpubdata.s3.amazonaws.com/',{'list-type':'2','prefix':prefix},cap=260000)
 if b is None:return []
 root=ET.fromstring(b)
 assert root.findtext('{*}IsTruncated')=='false'and root.findtext('{*}Prefix')==prefix
 items={v.findtext('{*}Key'):(int(v.findtext('{*}Size')),v.findtext('{*}ETag').strip('"'))for v in root.findall('{*}Contents')}
 results=[]
 for q in range(1,18):
  f=prefix+'kplr'+mid+'-'+DATES[q]+'_llc.fits'
  if f not in items:continue
  n,etag=items[f]; assert n>2880*5 and n%2880==0 and re.fullmatch('[0-9a-f]{32}(?:-[0-9]+)?',etag)
  results.append(dict(KIC=k,q=q,bytes=n,key=f,etag=etag,source=digest(b)))
 return results
if __name__=='__main__':
 (D/'objects').mkdir(exist_ok=True)
 pairs=read(D/'object_scope.csv');out=[]
 for a in pairs:
  v=inventory(a['KIC']);out.extend(v)
  qs={x['q']for x in v}
  if qs!={i+1 for i,v in enumerate(a['st_quarters'])if v=='1'}:print('diff',a['KIC'],qs,a['st_quarters'])
 write(D/'inventory.csv',out)
 print('wanted',len(pairs),'have',len(set(x['KIC']for x in out)),'quarters',len(out),'bytes',sum(x['bytes']for x in out))
