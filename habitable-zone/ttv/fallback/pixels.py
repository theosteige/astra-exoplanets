"""Check whether separately reserved pixel files exist by S3 directory names alone."""
from objects import *
def check(k):
 mid=k.zfill(9);prefix=f'kepler/public/target_pixel_files/{mid[:4]}/{mid}/'
 b=fetch(f'objects/{mid}_tpf.xml','https://stpubdata.s3.amazonaws.com/',{'list-type':'2','prefix':prefix},cap=260000)
 if b is None:return []
 root=ET.fromstring(b)
 assert root.findtext('{*}IsTruncated')=='false'and root.findtext('{*}Prefix')==prefix
 items={v.findtext('{*}Key'):(int(v.findtext('{*}Size')),v.findtext('{*}ETag').strip('"'))for v in root.findall('{*}Contents')}
 out=[]
 for q in range(1,18):
  name=prefix+'kplr'+mid+'-'+DATES[q]+'_lpd-targ.fits.gz'
  if name in items:
   n,tag=items[name];assert n>1000
   out.append(dict(KIC=k,q=q,key=name,bytes=n,etag=tag,source=digest(b)))
 return out
if __name__=='__main__':
 full=[]
 for r in read(D/'object_scope.csv'):full.extend(check(r['KIC']))
 write(D/'pixel_inventory.csv',full)
 print('object metadata',len(full),'quarters',len({q['KIC']for q in full}),'hosts',flush=True)
