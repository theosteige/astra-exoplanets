from pathlib import Path
import requests,concurrent.futures,json,datetime,hashlib,os,sys,time
ARCH=Path('archive')
def sha(x):return hashlib.sha256(x).hexdigest()
def get(p,url,retries=2):
 f=ARCH/p; m=f.with_suffix(f.suffix+'.json')
 if f.exists()and m.exists():
  data=f.read_bytes();meta=json.loads(m.read_text())
  assert meta['sha256']==sha(data)
  return data
 for i in range(retries):
  try:
   r=requests.get(url,timeout=(10,150),headers={'User-Agent':'K2PhotometryStudy/1.0'})
   r.raise_for_status()
   if len(r.content)<10:raise ValueError('short data')
   f.parent.mkdir(parents=True,exist_ok=True)
   f.write_bytes(r.content)
   m.write_text(json.dumps(dict(url=r.url,sha256=sha(r.content),size=len(r.content),time=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2))
   print(p,len(r.content),flush=True);return r.content
  except Exception as err:
   print('ERROR',p,str(err)[:130],flush=True)
   if i+1<retries:time.sleep(1+i*2)
 return None
def many(jobs,j=2):
 with concurrent.futures.ThreadPoolExecutor(j)as t:
  list(t.map(lambda z:get(*z),jobs))
if __name__=='__main__':
 many([('mast_bulk.html','https://archive.stsci.edu/missions-and-data/k2/k2-bulk-downloads'),
 ('k2sff.html','https://archive.stsci.edu/hlsp/k2sff'),
 ('apjs_readme.txt','https://cdsarc.cds.unistra.fr/ftp/J/ApJS/247/28/ReadMe'),
 ('apjs.dat.gz','https://cdsarc.cds.unistra.fr/ftp/J/ApJS/247/28/table1.dat.gz'),
 ('example.csv','https://exoplanetarchive.ipac.caltech.edu/cgi-bin/nstedAPI/nph-nstedAPI?table=k2targets&format=csv&where=epic_number=211579112'),
 ('everest.html','https://archive.stsci.edu/hlsp/everest')])
