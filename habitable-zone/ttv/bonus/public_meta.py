"""Pan-STARRS aggregate catalog and IRSA table schema. No epoch data requested."""
from matches import *
P=D/'surveys';P.mkdir(exist_ok=True)
def priority():
 a=[r for r in csv.DictReader((D/'opportunity.csv').open())if r['clear4']=='True'and 'ECL'not in r['classes']]
 return sorted(a,key=lambda r:float(r['Rlim']))
def survey(key,url,params):
 # Allow only metadata, aggregate detections, and public schema queries.
 assert url in ['https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv','https://irsa.ipac.caltech.edu/TAP/sync','https://mast.stsci.edu/api/v0/invoke']
 p=P/(key+'.csv');m=p.with_suffix('.meta.json')
 if p.exists():
  b=p.read_bytes();assert sha(b)==load(m)['sha256']
 else:
  begin=stamp();r=requests.get(url,params=params,timeout=(8,29));b=r.content
  if r.status_code!=200 or b.startswith(b'<'):raise ValueError([r.status_code,r.text[:138]])
  save(m,dict(url=r.url,requested=begin,received=stamp(),sha256=sha(b),bytes=len(b)));p.write_bytes(b)
 return b
def ps1(r):
 ra,dec=point(r,2012.);params={'ra':ra,'dec':dec,'radius':15./3600.,'nDetections.gte':3,
 'columns':'[objid,ramean,decmean,ndetections,ng,nr,ni,nz,ny,gmeanpsfmag,rmeanpsfmag,imeanpsfmag,zmeanpsfmag]'}
 b=survey('ps1_'+r['KIC'],'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv',params)
 return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
def irsa():
 q="SELECT table_name,description FROM TAP_SCHEMA.tables WHERE table_name LIKE 'ztf%'"
 return survey('irsa_ztf','https://irsa.ipac.caltech.edu/TAP/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
if __name__=='__main__':
 try:print(irsa()[:520],flush=True)
 except Exception as e:print('IRSA',str(e)[:135])
 for i,r in enumerate(priority()):
  try:print('PS1',i,r['KIC'],len(ps1(r)),flush=True)
  except Exception as e:
   print('PS1',str(e)[:123],flush=True)
   if i==0:break
