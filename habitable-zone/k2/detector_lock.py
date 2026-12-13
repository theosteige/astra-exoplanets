"""Freeze the neighboring K2 detector controls without using stellar fluxes.
Read-only public stellar catalog, exclusion metadata and target WCS only.
"""
import math,re,os
from acquire import *
from collections import defaultdict
BASE=Path('findings/secondary/212609826/combined')
PLAN=BASE/'detector_control_lock.json'
EXCLUDED=BASE/'additional_exclusions.csv'
DSET=BASE/'detector_controls.csv'
def angles(t):
 d,m,s=re.split('[hmds]',t)[:3];return (-1 if t.startswith('-')else 1)*(abs(float(d))+float(m)/60+float(s)/3600)
def xy(ra,dec):return (ra-199.673325)*math.cos(math.radians(10.367399)),dec+10.367399
def bcsv(rows):
 b=io.StringIO();w=csv.DictWriter(b,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows);return b.getvalue().encode()
def extra(public,independent):
 out={}
 for file in [public,independent]:
  for q in csv.DictReader(Path(file).open()):
   id=re.search(r'[2][0-9]{8}',q.get('epic',q.get('epic_hostname','')))
   if not id:continue
   try:ra,dec=float(q['ra']),float(q['dec'])
   except (TypeError,ValueError):continue
   if max(map(abs,xy(ra,dec)))>2.:continue
   e=int(id[0]);out[e]=dict(epic=e,ra=ra,dec=dec)
 assert out
 b=bcsv(list(out.values()))
 if EXCLUDED.exists():assert EXCLUDED.read_bytes()==b
 else:write(EXCLUDED,b)
def wcs(c):
 p=A/('checks/212609826/tpf_6.fits.gz'if c==6 else'combined/212609826/tpf_17.fits.gz')
 head=gzip.open(p,'rb').read(80000).decode('latin1')
 keys=['1CRV5P','2CRV5P','1CRPX5','2CRPX5','1CDLT5','2CDLT5','11PC5','12PC5','21PC5','22PC5','CHANNEL']
 z={head[i:i+8].strip():float(head[i+10:i+30])for i in range(0,len(head),80)if head[i:i+8].strip()in keys}
 def predict(a,b):
  m,n,o,v=[z[k]for k in keys[6:10]];a,b=a/z['1CDLT5'],b/z['2CDLT5']
  return z['1CRV5P']+z['1CRPX5']-1.+(a*v-b*n)/(m*v-n*o),z['2CRV5P']+z['2CRPX5']-1.+(b*m-a*o)/(m*v-n*o)
 return predict,int(z['CHANNEL'])
def choose():
 catalog=A/'nasa_k2.csv'
 assert sha(catalog.read_bytes())==json.loads((D/'split.json').read_bytes())['sources']['nasa_k2.csv']['sha256']
 stars=set();areas=[];available=defaultdict(list)
 for name in [D/'sample.csv',D/'external/sample.csv',D/'blocked/sample.csv',EXCLUDED]:
  for row in csv.DictReader(name.open()):
   stars.add(int(row['epic']));x,y=xy(float(row['ra']),float(row['dec']))
   if max(abs(x),abs(y))<1.:areas.append((x,y))
 grids={j:wcs(j)for j in [6,17]}
 for row in csv.reader(catalog.open()):
  if len(row)==1 and 'nstedapi' in row[0]:continue
  e,tm,c,m,t,r,mass,k,d,ra,dec=row
  if c not in ['6','17']or not m or not e.isnumeric():continue
  c,e,m=int(c),int(e),float(m)
  if e in stars or not(11.5<=m<=16.):continue
  a,b=15.*angles(ra),angles(dec)
  x,y=xy(a,b);sep=math.hypot(x,y)
  if sep>.77:continue
  pix,ch=grids[c]
  xx,yy=pix(x,y)
  if not(60.<xx<1050. and 45.<yy<990.):continue
  boundary=min([math.hypot(x-i,y-j)for i,j in areas])*3600.
  if boundary<106.:continue
  available[c].append(dict(epic=e,campaign=c,channel=ch,ra=a,dec=b,kepmag=m,sep_deg=sep,min_exclusion_arcsec=boundary))
 rows=[]
 for c in [6,17]:
  near=sorted(available[c],key=lambda r:r['sep_deg'])
  print(c,'candidates',len(near),flush=True)
  seen=set()
  for r in near:
   if len(seen)>=96:break
   if r['epic']in seen:continue
   seen.add(r['epic']);rows.append(r)
  assert len(seen)>=50
 b=bcsv(rows)
 if PLAN.exists():
  assert DSET.read_bytes()==b and sha(b)==json.loads(PLAN.read_bytes())['sha256']
 else:
  write(DSET,b)
  write(PLAN,(json.dumps(dict(utc=stamp(),sha256=sha(b),extra_sha256=sha(EXCLUDED.read_bytes()),count=len(rows),selection='nearest same-channel K2 controls, magnitude 11.5–16, excluding all search rosters and catalogued K2 planet hosts by >=106 arcsec'),indent=2)+'\n').encode())
 print('control_lock',sha(PLAN.read_bytes()),flush=True)
if __name__=='__main__':
 if len(sys.argv)>1:extra(*sys.argv[1:3])
 choose()
