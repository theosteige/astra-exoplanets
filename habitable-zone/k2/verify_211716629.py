"""Reproduce training and apply the sealed EPIC 211716629 C16 test once authorized."""
from register_211716629 import *
from verify_c16_pair import compare
from everest_prefix import prefix
from prep import get
from acquire import retrieve,session
from search import series
from astropy.io import fits
import argparse,gzip
def source(e,digest,kind):
 q=authorized(digest)
 if e!=E:raise ValueError('wrong target')
 if kind=='K2SFF':
  b,m=retrieve(e,16,'test',verifier=lambda k,c:k==E and c==16 and authorized(digest)['test']==16)
  t,y=series(b)
  return t,y,{k:m[k]for k in ('sha256','size','url','time')}
 if kind=='PDC':
  path=f'test/{E}_pdc16.fits';u=q['pdc'];assert u==address(e,16,'mast')
  b=get(path,u)
  if b is None:b=get(path,u.replace('https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/'))
  if b is None:raise RuntimeError('unavailable PDCSAP')
  m=json.loads((A/(path+'.json')).read_bytes())
  fcol,qcol='PDCSAP_FLUX','SAP_QUALITY'
 elif kind=='FCOR':
  u=q['primary'];assert u==address(e,16,'ever')
  f=A/'test'/f'{E}_ever16.fits.gz';meta=f.with_suffix('.json')
  if not f.exists()or not meta.exists():
   with session().get(u,headers={'Range':'bytes=0-699999','Accept-Encoding':'identity'},stream=True,timeout=(10,55))as r:
    r.raise_for_status()
    if r.status_code==206:assert r.headers['Content-Range'].startswith('bytes 0-')
    b=prefix(r.raw.read(700000))
   m=dict(url=u,sha256=sha(b),size=len(b),time=stamp())
   write(f,gzip.compress(b,mtime=0));write(meta,pack(m))
  else:
   b=gzip.decompress(f.read_bytes());m=json.loads(meta.read_bytes())
   assert m['sha256']==sha(b)and m['url']==u
  fcol,qcol='FCOR','QUALITY'
 else:raise ValueError(kind)
 with fits.open(io.BytesIO(b),memmap=False)as h:
  a,d=h[0].header,h[1].header
  assert int(a['KEPLERID'])==e
  assert int(a['CAMPAIGN'])==16
  assert d['BJDREFI']==2454833 and d['TIMESYS']=='TDB'
  z=h[1].data;t=z['TIME'].astype(float);fl=z[fcol].astype(float)
  k=np.isfinite(t)&np.isfinite(fl)&(fl>0)&((z[qcol].astype(int)&1130799)==0)
  t=t[k];y=(fl[k]/np.median(fl[k])-1.)*1.e6
 return t,y,m
def replay(digest,refit=False,retrieve_new=False):
 meta=authorized(digest)
 if refit:
  x,f=rows()
  compare(f,json.loads((TEST/'forecast.json').read_bytes()))
  np.testing.assert_allclose(x,read_draws(),rtol=1.e-9,atol=1.e-9)
  injecting(read_draws());compare(control_replay(),meta['previous_controls'])
  print('Discovery fit, synthetic controls and published positive controls replayed',flush=True)
 if retrieve_new:
  x=read_draws();data={};sources={}
  for label in ('FCOR','PDC','K2SFF'):
   t,y,info=source(E,digest,label)
   if not(3250<t.min()<t.max()<3350 and np.diff(t).min()>0.):raise ValueError('wrong data coverage')
   sources[label]=info;data[label]=measures(t,y,x)
   print(label,{k:(round(j['dip']['corrected'],4),round(j['dip']['phase_rank'],6))for k,j in data[label].items()},assess(data[label]['nominal']),flush=True)
  result=dict(epic=E,seal_sha256=digest,sources=sources,scores=data,assessments={k:assess(q['nominal'])for k,q in data.items()},outcome=decide(data))
  if not RESULT.exists():write(RESULT,pack(result))
  else:
   prior=json.loads(RESULT.read_bytes())
   for key in sources:assert sources[key]['sha256']==prior['sources'][key]['sha256']
   for key in ('epic','seal_sha256','scores','assessments','outcome'):compare(result[key],prior[key])
 if RESULT.exists():
  old=json.loads(RESULT.read_bytes())
  assert old['seal_sha256']==digest and old['epic']==E and old['outcome']==decide(old['scores'])
  print('Outcome',old['outcome'],sha(RESULT.read_bytes()),flush=True)
 print('Verified seal',digest,flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('digest')
 a.add_argument('--refit',action='store_true');a.add_argument('--retrieve',action='store_true')
 z=a.parse_args();replay(z.digest,z.refit,z.retrieve)
