"""Evaluate the locked C17 recovery for one EPIC. Explicit seal digest required."""
import io, sys
from astropy.io import fits
import numpy as np
from acquire import A,retrieve,json,sha,write
from search import series
from prep import get
from c17_score import E,PATH,assess,evaluate,filter_series,discovery
from register_212609826 import SEAL,DESIGN,C17,DRAWS,dumps,authorized
RESULT=C17/'result.json'
def pdc(meta):
 f=f'test/{E}_pdc17.fits'
 b=get(f,meta['primary'])
 if not b:
  u=meta['primary'].replace('https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/')
  b=get(f,u)
 if not b:raise RuntimeError('primary data unavailable')
 with fits.open(io.BytesIO(b),memmap=False)as h:
  v=h[1].data
  assert h[0].header['KEPLERID']==E and h[0].header['CAMPAIGN']==17
  assert h[1].header['BJDREFI']==2454833 and h[1].header['TIMESYS']=='TDB'
  t=v['TIME'].astype(float);f0=v['PDCSAP_FLUX'].astype(float)
  ok=np.isfinite(t)&np.isfinite(f0)&(f0>0)&((v['SAP_QUALITY'].astype(int)&1130799)==0)
  t=t[ok];y=(f0[ok]/np.median(f0[ok])-1.)*1.e6
 assert 3340<t.min()<t.max()<3420
 return filter_series(t,y),json.loads((A/(f+'.json')).read_bytes())
def sff(digest):
 b,q=retrieve(E,17,'test',verifier=lambda e,c:authorized(digest)['test']==c and e==E)
 t,y=series(b)
 assert 3340<t.min()<t.max()<3420
 return filter_series(t,y),q
def source(q):
 return {k:q[k]for k in ['url','sha256','size','time']}
def evaluate_once(digest):
 meta=authorized(digest)
 draws=np.loadtxt(DRAWS,delimiter=',')
 assert draws.shape==(1024,5)
 data,p1=pdc(meta)
 if RESULT.exists():assert json.loads(RESULT.read_bytes())['pdc_source']['sha256']==p1['sha256']
 primary=evaluate(data,draws)
 print('primary',primary,flush=True)
 alt,p2=sff(digest)
 if RESULT.exists():assert json.loads(RESULT.read_bytes())['sff_source']['sha256']==p2['sha256']
 # The only permitted secondary timing is the C6 draw selected on the primary.
 chosen=draws[[primary['dip']['sample']]]
 secondary=assess(alt,chosen)
 print('secondary',secondary,flush=True)
 ok=bool(primary['primary_pass']and secondary['z']>=3.5 and secondary['positive']>=2)
 out=dict(seal_sha256=digest,pdc_source=source(p1),sff_source=source(p2),primary=primary,secondary=secondary,
  outcome='recovered'if ok else 'miss')
 if RESULT.exists():
  old=json.loads(RESULT.read_bytes())
  assert old['seal_sha256']==digest and old['outcome']==out['outcome']
  def compare(a,b):
   if isinstance(a,dict):
    for k,v in a.items():compare(v,b[k])
   elif isinstance(a,list):
    assert len(a)==len(b)
    for v,w in zip(a,b):compare(v,w)
   elif isinstance(a,float):assert np.isclose(a,b,rtol=1.e-6,atol=1.e-7),(a,b)
   else:assert a==b,(a,b)
  for k in ['primary','secondary']:compare(old[k],out[k])
 else:write(RESULT,dumps(out))
 print('verified',out['outcome'],sha(RESULT.read_bytes()),flush=True)
if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser()
 parser.add_argument('seal_sha256')
 parser.add_argument('--refit',action='store_true')
 parser.add_argument('--retrieve',action='store_true')
 args=parser.parse_args()
 authorized(args.seal_sha256)
 if args.refit:
  assert np.allclose(discovery(),np.loadtxt(DRAWS,delimiter=','),rtol=1.e-10,atol=1.e-9)
  print('refit verified',flush=True)
 if args.retrieve:evaluate_once(args.seal_sha256)
