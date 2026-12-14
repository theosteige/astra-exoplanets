"""Restore one eligible TGLC discovery cache from recorded hashes. Fails closed. No overwrite."""
from pathlib import Path
import csv,gzip,hashlib,io,json,sys,re,zlib,datetime,collections,time
import numpy as np
import requests
from astropy.io import fits
D=Path(__file__).resolve().parent
EXPECTED='e3f4e5497e3dda832fda8fa393a6a1203a04d18f6d5bc3e2a68bfb440ec0210c'
def sha(v):return hashlib.sha256(v).hexdigest()
def ledger():
 assert __debug__
 raw=(D/'inventory.json').read_bytes();assert sha(raw)==EXPECTED
 s=json.loads(raw)
 def entries(n):
  v=(D/n).read_bytes();assert sha(v)==s['sha256'][n]
  return list(csv.DictReader(io.StringIO(gzip.decompress(v).decode())))
 table={r['source_id']:r for r in entries('eligible.csv.gz')};sources=collections.defaultdict(dict)
 for row in entries('public.csv.gz'):
  g=row['source_id'];i=row['s'];assert g in table and i not in sources[g]and 1<=int(i)<=55
  assert re.fullmatch('[0-9a-f]{64}',row['sha256'])and int(row['bytes'])<2_000_000
  sources[g][i]=row
 assert len(table)==len(sources)==1061 and sum(map(len,sources.values()))==6063
 assert all(len(sources[g])==int(v['received'])for g,v in table.items())
 return table,sources
def parse(raw,g,s,v):
 assert sha(raw)==v['sha256']and len(raw)==int(v['bytes'])
 with fits.open(io.BytesIO(raw),memmap=False)as hd:
  h=hd[0].header;assert int(h['GAIADR3'])==int(g)and int(h['SECTOR'])==int(s)
  assert f"/cam{int(h['CAMERA'])}-ccd{int(h['CCD'])}/"in v['url']
  a=hd[1].data
  return np.rec.fromarrays([a['time'].astype('f8'),a['cal_aper_flux'].astype('f4'),a['cal_psf_flux'].astype('f4'),(a['TESS_flags']!=0).astype('u1')+2*(a['TGLC_flags']!=0).astype('u1')],names='t,a,p,f')
def source(sig,session,g,s,v):
 links=['https://stpubdata.s3.amazonaws.com/mast/hlsp','https://archive.stsci.edu/hlsps']
 assert v['url'].startswith(links[1]+'/tglc/')
 suffix=v['url'][len(links[1]):];ss=int(s)
 assert re.fullmatch(fr'/tglc/s{ss:04d}/cam[1-4]-ccd[1-4]/(?:[0-9]{{4}}/){{4}}hlsp_tglc_tess_ffi_gaiaid-{g}-s{ss:04d}-cam[1-4]-ccd[1-4]_tess_v1_llc[.]fits',suffix)
 errors=[]
 for prefix in links:
  try:
   with session.get(prefix+suffix,stream=True,allow_redirects=False,timeout=(8.,32.))as r:
    if r.status_code!=200:raise ValueError(r.status_code)
    buf=io.BytesIO()
    for chunk in r.iter_content(65536):
     if buf.tell()+len(chunk)>int(v['bytes']):raise ValueError('Oversized')
     buf.write(chunk)
   raw=buf.getvalue()
   if len(raw)!=int(v['bytes'])or sha(raw)!=v['sha256']:raise ValueError('Archive changed')
   sig.append(dict(g=g,s=s,bytes=len(raw),sha256=sha(raw),url=prefix+suffix,utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
   return raw
  except Exception as exc:errors.append(str(exc))
 raise ValueError((g,s,errors))
def reconstruct(g,table,sources,session,directory=None):
 assert g in table and g.isdecimal()
 v=table[g];out=D if directory is None else Path(directory);p=out/(g+'.npz')
 if directory is not None and (p.exists()or p.is_symlink()):raise FileExistsError(p)
 series={};log=[]
 for s,m in sources[g].items():
  raw=source(log,session,g,s,m);series[s]=parse(raw,g,s,m)
 tmp=io.BytesIO();np.savez_compressed(tmp,**series);raw=tmp.getvalue()
 assert len(raw)==int(v['bytes']) and sha(raw)==v['sha256']
 if directory is not None:
  out.mkdir(parents=True,exist_ok=True)
  with p.open('xb')as f:f.write(raw)
  assert sha(p.read_bytes())==v['sha256']
 return dict(id=g,product=sha(raw),size=len(raw),visits=log)
if __name__=='__main__':
 assert sys.argv[1].isdecimal()and len(sys.argv)in (2,3)
 t,a=ledger()
 with requests.Session()as s:print(json.dumps(reconstruct(sys.argv[1],t,a,s,*sys.argv[2:]),indent=1))
