"""Retrieve nearby same-detector comparison products using the fixed exclusion list."""
from detector_lock import *
from prep import get
L='3304fda9f5bc80246e5761249725a7e68222504e3d0c94eb2d4367b16a8bbad4'
def choices():
 assert sha(PLAN.read_bytes())==L
 assert sha(DSET.read_bytes())==json.loads(PLAN.read_bytes())['sha256']
 exclude={int(a['epic'])for f in [D/'sample.csv',D/'external/sample.csv',D/'blocked/sample.csv',EXCLUDED]for a in csv.DictReader(f.open())}
 for row in csv.DictReader(DSET.open()):
  e,c=int(row['epic']),int(row['campaign']);assert e not in exclude and c in [6,17]
  assert float(row['min_exclusion_arcsec'])>=106.
  d=f'{e:09d}';url=f'https://archive.stsci.edu/missions/k2/lightcurves/c{c}/{d[:4]}00000/{d[4:6]}000/ktwo{e}-c{c:02d}_llc.fits'
  file=f'detector/{e}_c{c}.fits'
  yield e,c,file,url
def fetch():
 out=[]
 for e,c,f,u in choices():
  b=get(f,u,2)
  if not b or not b.startswith(b'SIMPLE'):print('Unavailable',e,c,flush=True);continue
  head=b[:14000].decode('latin1')
  fields={head[i:i+8].strip():int(head[i+10:i+30])for i in range(0,len(head),80)if head[i:i+8].strip()in ['KEPLERID','CAMPAIGN','CHANNEL']}
  assert fields['KEPLERID']==e and fields['CAMPAIGN']==c
  out.append(dict(epic=e,campaign=c,channel=fields['CHANNEL'],size=len(b),sha256=sha(b),url=u))
 p=BASE/'detector_provenance.csv';b=bcsv(out)
 if p.exists():assert p.read_bytes()==b
 else:write(p,b)
 print(len(out),'available',sha(b))
if __name__=='__main__':fetch()
