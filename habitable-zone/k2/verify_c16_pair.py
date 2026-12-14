"""Verify the registered K2 pair or open the two designated C16 products."""
from register_c16_pair import *
from c16_score import score,adjudicate
from astropy.io import fits
from prep import get
import argparse
RESULT=OUT/'result.json'
def pdc_test(e,entry,digest):
 q=authorized(digest)
 if e not in PAIRS or q['forecasts'][str(e)]!=entry:raise RuntimeError('unregistered')
 u=address(e,16,'mast');f=f'test/{e}_pdc16.fits';assert entry['pdc_url']==u
 b=get(f,u)
 if b is None:b=get(f,u.replace('https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/'))
 if b is None:raise RuntimeError('no PDC data')
 with fits.open(io.BytesIO(b),memmap=False)as h:
  assert h[0].header['KEPLERID']==e and h[0].header['CAMPAIGN']==16
  assert h[1].header['BJDREFI']==2454833 and h[1].header['TIMESYS']=='TDB'
  d=h[1].data;t=d['TIME'].astype(float);f0=d['PDCSAP_FLUX'].astype(float)
  k=np.isfinite(t)&np.isfinite(f0)&(f0>0)&((d['SAP_QUALITY'].astype(int)&1130799)==0)
  t=t[k];y=(f0[k]/np.median(f0[k])-1.)*1.e6
 assert 3250<t.min()<t.max()<3350 and min(np.diff(t))>0
 return t,y,json.loads((A/(f+'.json')).read_bytes())
def one(e,digest):
 q=authorized(digest)
 assert e in PAIRS
 entry=q['forecasts'][str(e)]
 x=np.loadtxt(OUT/f'{e}_draws.csv',delimiter=',',skiprows=1);assert x.shape==(1024,5)
 t,y,m=pdc_test(e,entry,digest)
 p=score(16,t,y,x)
 b,m2=retrieve(e,16,'test',verifier=lambda target,c:target==e and c==16 and authorized(digest)['test']==16)
 t,y=series(b);assert 3250<t.min()<t.max()<3350
 s=score(16,t,y,x)
 verdict=adjudicate(p,s,PAIRS[e])
 print(e,verdict,'PDC',p['dip'],'SFF',s['dip'],flush=True)
 return dict(epic=e,outcome=verdict,pdc=p,sff=s,pdc_source=m,sff_source=m2)
def compare(a,b):
 if isinstance(a,dict):
  assert set(a)==set(b)
  for k in a:compare(a[k],b[k])
 elif isinstance(a,list):
  assert len(a)==len(b)
  for u,v in zip(a,b):compare(u,v)
 elif isinstance(a,float):assert np.isclose(a,b,rtol=1.e-6,atol=2.e-6),(a,b)
 else:assert a==b,(a,b)
def replay(digest,refit=False,online=False):
 q=authorized(digest)
 if refit:
  compare(forecast(),q['forecasts']);compare(synthetic(),q['synthetic']);compare(control_replay(),q['control_replay'])
 if online:
  trials=[one(e,digest)for e in PAIRS]
  if not RESULT.exists():write(RESULT,pack(dict(seal_sha256=digest,trials=trials)))
  else:
   published=json.loads(RESULT.read_bytes())
   assert published['seal_sha256']==digest
   for a,b in zip(trials,published['trials'],strict=True):
    for k in ('pdc_source','sff_source'):assert a.pop(k)['sha256']==b.pop(k)['sha256']
    compare(a,b)
 if RESULT.exists():
  result=json.loads(RESULT.read_bytes());assert result['seal_sha256']==digest
  for e,row in zip(PAIRS,result['trials'],strict=True):
   assert row['epic']==e and row['outcome']==adjudicate(row['pdc'],row['sff'],PAIRS[e])
   print(e,row['outcome'],row['pdc']['dip']['corrected'],row['sff']['dip']['corrected'])
  print('outcome SHA-256',sha(RESULT.read_bytes()))
 print('verified',digest)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('digest')
 a.add_argument('--refit',action='store_true');a.add_argument('--retrieve',action='store_true')
 z=a.parse_args();replay(z.digest,z.refit,z.retrieve)
