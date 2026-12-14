"""Cache PDCSAP and quality metadata for late K discovery campaigns only."""
from acquire import *
from check_products import address
from astropy.io import fits
import numpy as np
BASE=D/'latek'
SPLIT='511e9a97215370462e5b37a076bfc9f040d950afd6d0c8477226202e70a21916'
@lru_cache()
def roster():
 m=(BASE/'split.json').read_bytes();assert sha(m)==SPLIT
 for name,h in json.loads(m)['files'].items():assert sha((BASE/name).read_bytes())==h
 d={}
 for row in csv.DictReader((BASE/'sample.csv').open()):
  row['epic']=int(row['epic'])
  for k in ('r','mass','t','lum','mag','prv','prg','pmg','pem','pmin','pmax','dur_h','depth1','snr1','score'):row[k]=float(row[k])
  for k in ('train','test','all'):row[k]=tuple(map(int,row[k].split()))
  assert not (set(row['train'])&set(row['test'])) and 16 not in row['train']
  r=SimpleNamespace(**row,control='',origin='TIC',known='False')
  d[r.epic]=r
 return d
def source(e,c):
 if c not in roster()[e].train:raise ValueError('reserved')
 p=A/'latek'/f'{e}_{c}.npz';m=p.with_suffix('.json')
 if p.is_file()and m.is_file():
  q=json.loads(m.read_bytes())
  assert q['epic']==e and q['camp']==c and q['split']==SPLIT and sha(p.read_bytes())==q['npz']
  return p,q
 u=address(e,c,'mast')
 res=session().get(u,timeout=(10,38));res.raise_for_status();b=res.content
 with fits.open(io.BytesIO(b),memmap=False)as h:
  a,d=h[0].header,h[1].header
  assert int(a['KEPLERID'])==e and int(a['CAMPAIGN'])==c
  assert d['BJDREFI']==2454833 and d['TIMESYS']=='TDB'
  z=h[1].data;t=z['TIME'].astype(float);f=z['PDCSAP_FLUX'].astype(float);q=z['SAP_QUALITY'].astype(np.int32)
  good=np.isfinite(t);t=t[good];f=f[good];q=q[good]
  assert len(t)>250 and min(np.diff(t))>0
  s=io.BytesIO();np.savez_compressed(s,t=t,f=f,q=q)
  info=dict(epic=e,camp=c,split=SPLIT,url=u,size=len(b),sha256=sha(b),npz=sha(s.getvalue()),n=len(t),utc=stamp(),channel=a['CHANNEL'],crowdsap=d.get('CROWDSAP'))
 write(p,s.getvalue());write(m,(json.dumps(info)+'\n').encode())
 return p,info
def curves(e):
 for c in roster()[e].train:
  p,m=source(e,c)
  with np.load(p,allow_pickle=False)as h:
   keep=np.isfinite(h['f'])&(h['f']>0)&((h['q']&1130799)==0);t=h['t'][keep];f=h['f'][keep]
   if len(t)<180:continue
   yield c,t,(f/np.median(f)-1.)*1.e6,m
def fetch(i=0,n=1300):
 entries=list(roster().values())[i:n];seq=[(r.epic,c)for r in entries for c in r.train]
 start=time.monotonic();success=0
 for j,(e,c)in enumerate(seq,1):
  try:p,q=source(e,c);success+=1
  except Exception as ex:print('ERROR',e,c,repr(ex)[:150],flush=True)
  if j<4 or j%30==0 or j==len(seq):print(stamp(),j,len(seq),success,round(time.monotonic()-start,1),'s',flush=True)
def audit():
 f=io.StringIO();z=csv.writer(f,lineterminator='\n')
 cols='epic camp sha256 size n url channel crowdsap'.split();z.writerow(cols)
 for r in roster().values():
  for c in r.train:
   p,q=source(r.epic,c);z.writerow([q[k]for k in cols])
 target=BASE/'inputs.csv';b=f.getvalue().encode()
 if target.exists():assert target.read_bytes()==b
 else:write(target,b)
 print(sha(b),flush=True)
if __name__=='__main__':
 if sys.argv[1]=='fetch':fetch(*map(int,sys.argv[2:]))
 elif sys.argv[1]=='audit':audit()
