"""MAST resource reader for the frozen second-reduction subset. No reserved products."""
from acquire import *
from pdc_plan import selected
from check_products import address
from astropy.io import fits
import numpy as np
from collections import Counter
PLAN='b7d217b0278d435f2edab04c81c34ee1bd097e1185d2e799d2d3ba173e08ca4d'
COLUMNS='TIME PDCSAP_FLUX PDCSAP_FLUX_ERR SAP_FLUX SAP_QUALITY POS_CORR1 POS_CORR2 MOM_CENTR1 MOM_CENTR2'.split()

@lru_cache()
def pdc_sample():
 b=(D/'pdc.json').read_bytes();a=sample()
 if sha(b)!=PLAN:raise RuntimeError('selection changed')
 plan=json.loads(b)
 assert plan['parent']==LOCK and plan['epics']==selected(a)
 return {e:a[e]for e in plan['epics']}

def disk(e,c):
 if c not in pdc_sample()[e].train:raise ValueError('withheld campaign')
 p=A/'pdc'/f'{e}_c{c}.npz'
 return p,p.with_suffix('.json')
def extract(e,c,b):
 with fits.open(io.BytesIO(b),memmap=False)as hd:
  a,h=hd[0].header,hd[1].header
  assert int(a['KEPLERID'])==e and int(a['CAMPAIGN'])==c
  assert int(h['BJDREFI'])==2454833 and h['TIMESYS']=='TDB'
  cols={k:np.asarray(hd[1].data[k]).copy() for k in COLUMNS}
  assert len(cols['TIME'])>=350
  raw=io.BytesIO();np.savez_compressed(raw,**cols)
  return raw.getvalue(),dict(n=len(cols['TIME']),channel=a.get('CHANNEL'),module=a.get('MODULE'),crowdsap=h.get('CROWDSAP'),origin=a.get('ORIGIN'))
def retrieve_pdc(e,c):
 p,m=disk(e,c)
 if p.exists()and m.exists():
  q=json.loads(m.read_text())
  assert sha(p.read_bytes())==q['npz'] and q['lock']==PLAN and q['epic']==e and q['camp']==c
  return q
 known=A/f'checks/{e}/mast_{c}.fits'
 url=address(e,c,'mast')
 if known.is_file():
  b=known.read_bytes();h=json.loads(known.with_suffix('.fits.json').read_text())
  assert sha(b)==h['sha256']and h['url']==url
 else:
  res=session().get(url,timeout=(10,35));res.raise_for_status();b=res.content
 if not b.startswith(b'SIMPLE')or len(b)>1500000:raise ValueError('not a K2 LC product')
 raw,q=extract(e,c,b)
 q.update(epic=e,camp=c,url=url,sha256=sha(b),size=len(b),lock=PLAN,npz=sha(raw),utc=stamp())
 write(p,raw);write(m,json.dumps(q).encode())
 return q
def load(e,c):
 p,m=disk(e,c);q=retrieve_pdc(e,c)
 with np.load(p,allow_pickle=False)as f:return {k:f[k]for k in COLUMNS},q
def products(r,mask=1130799,column='PDCSAP_FLUX'):
 for c in r.train:
  v,q=load(r.epic,c)
  t=v['TIME'];u=v[column]
  ok=np.isfinite(t)&np.isfinite(u)&(u>0)&((v['SAP_QUALITY']&mask)==0)
  t=np.ascontiguousarray(t[ok],dtype=float)
  if len(t)<150:continue
  assert min(np.diff(t))>0
  y=u[ok].astype(float)
  yield c,t,(y/np.median(y)-1.)*1.e6,q
def get_batch(a=0,b=100000,jobs=1):
 from concurrent.futures import ThreadPoolExecutor
 t=time.monotonic();stars=list(pdc_sample().values())[a:b]
 seq=[(r.epic,c)for r in stars for c in r.train]
 def fetch(v):
  try:return retrieve_pdc(*v)['size']
  except Exception as err:print('error',v,repr(err)[:175],flush=True);return 0
 print(stamp(),'PDC discovery photometry',len(seq),flush=True)
 n=total=0
 with ThreadPoolExecutor(max_workers=jobs)as pool:
  for i,z in enumerate(pool.map(fetch,seq),1):
   n+=bool(z);total+=z
   if i<=3 or i%50==0 or i==len(seq):print(stamp(),i,n,i-n,round(total/1.e6,2),'MB',round(time.monotonic()-t,1),'s',flush=True)
def verify(create=False):
 path=D/'pdc_inputs.csv';s=io.StringIO();w=csv.writer(s,lineterminator='\n')
 w.writerow(['epic','code','sha256','channel','n','size'])
 for r in pdc_sample().values():
  for c in r.train:
   q=retrieve_pdc(r.epic,c);w.writerow([r.epic,c,q['sha256'],q['channel'],q['n'],q['size']])
 data=s.getvalue().encode()
 if create:
  if path.exists():raise RuntimeError('ledger exists')
  write(path,data)
 else:assert path.read_bytes()==data
 print(stamp(),path,sha(data))
if __name__=='__main__':
 if sys.argv[1]=='fetch':get_batch(*map(int,sys.argv[2:]))
 elif sys.argv[1]in ('create','verify'):verify(sys.argv[1]=='create')
 else:raise ValueError(sys.argv[1])
