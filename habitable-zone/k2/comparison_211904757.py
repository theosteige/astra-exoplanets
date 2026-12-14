"""Select bright K2 neighbors on the same channels for an independent roll test.

No K2 exposures from the comparison stars are opened until the membership
and mission identifiers have been frozen in the control selection. All
coordinates outside the target and comparison stars are mask metadata.
"""
import re,sys
from collections import defaultdict
from pixels_211904757 import *
from acquire import D,stamp
from scipy.spatial import cKDTree
DEST=ROOT/'controls'
DSM=DEST/'members.csv';MASK=DEST/'excluded.csv';SELECTION=DEST/'selection.json'
def angles(t):
 d,m,s=re.split('[hmds]',t)[:3]
 return (-1 if t.startswith('-')else 1)*(abs(float(d))+float(m)/60+float(s)/3600)
def xy(a,b):return (a-STAR[0])*math.cos(math.radians(STAR[1])),b-STAR[1]
def asbytes(rows):
 b=io.StringIO();w=csv.DictWriter(b,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 return b.getvalue().encode()
def fixed(p,b):
 if p.is_file():assert p.read_bytes()==b,p
 else:write(p,b)
def build_mask(root):
 root=Path(root)
 sources=dict(primary=D/'sample.csv',external=D/'external/sample.csv',blocked=D/'blocked/sample.csv',lateK=D/'latek/potential.csv',
  NEA=A/'k2pandc.csv',outerK2=root/'outer/kbridge/eligible.csv',outerTESS=root/'outer/target_list.csv',
  survey=root/'survey/stars.csv',hybrid=root/'survey/hybrid/stars.csv.gz',ffia=root/'ffi/cohort.csv',ffib=root/'ffi/frontier_proposal.csv',ffic=root/'ffi2/roster.csv')
 rows=[];journal={}
 for label,p in sources.items():
  n=0
  opener=gzip.open if p.suffix=='.gz'else open
  with opener(p,'rt')as h:
   for row in csv.DictReader(h):
    a,b=('ra16','dec16')if label in ('survey','hybrid')else('ra','dec')
    try:ra,dec=float(row[a]),float(row[b])
    except (KeyError,TypeError,ValueError):continue
    if not math.hypot(*xy(ra,dec))<1.6:continue
    ep=re.search('[2][0-9]{8}',row.get('epic',row.get('epic_hostname','')))
    rows.append(dict(source=label,epic=ep.group()if ep else '',ra=ra,dec=dec,exclude_arcsec=305. if label.startswith('ffi')else 110.))
    n+=1
  journal[label]=dict(sha256=sha(p.read_bytes()),nearby=n)
 fixed(MASK,asbytes(rows))
 fixed(DEST/'mask_sources.json',(json.dumps(journal,indent=2)+'\n').encode())
def choose():
 confirmed_test()
 cat=A/'nasa_k2.csv';expected=json.loads((D/'split.json').read_bytes())['sources']['nasa_k2.csv']['sha256']
 assert sha(cat.read_bytes())==expected
 avoid=set();areas=[];limit=[]
 for row in csv.DictReader(MASK.open()):
  if row['epic']:avoid.add(int(row['epic']))
  areas.append(xy(float(row['ra']),float(row['dec'])));limit.append(float(row['exclude_arcsec']))
 assert E in avoid
 grids={}
 for c in CYCLES:
  data,h,ap,header,meta=pixels(c)
  with warnings.catch_warnings():
   warnings.simplefilter('ignore',FITSFixedWarning)
   w=WCS(h,naxis=2)
  grids[c]=(w,np.array([h['CRVAL1P'],h['CRVAL2P']]),header['CHANNEL'])
 areas=np.array(areas);limit=np.array(limit)
 candidates=defaultdict(dict)
 for row in csv.reader(cat.open()):
  if len(row)!=11:continue
  e,tm,c,m,t,r,mass,k,d,ra,dec=row
  if c not in ('5','16','18') or not e.isnumeric()or not m:continue
  c,e,m=int(c),int(e),float(m)
  if e in avoid or not(11.65<=m<=14.35):continue
  a,b=15.*angles(ra),angles(dec);x,y=xy(a,b);sep=math.hypot(x,y)
  if sep>.80:continue
  w,off,ch=grids[c];px,py=off+w.all_world2pix([[a,b]],0)[0]
  if not (70.<px<1040. and 50.<py<980.):continue
  dists=3600.*np.hypot(areas[:,0]-x,areas[:,1]-y)
  if np.any(dists<limit):continue
  candidates[c][e]=dict(epic=e,campaign=c,channel=ch,ra=a,dec=b,kepmag=m,sep_deg=sep,min_exclusion_arcsec=dists.min())
 rows=[]
 for c in CYCLES:
  vals=sorted(candidates[c].values(),key=lambda x:(x['sep_deg'],x['epic']))
  print(c,len(vals),'eligible',flush=True)
  assert len(vals)>=18
  rows.extend(vals[:32])
 fixed(DSM,asbytes(rows))
 manifest=dict(mask=sha(MASK.read_bytes()),catalog=expected,selected=sha(DSM.read_bytes()),count=len(rows),
  scope='Comparisons only. Up to 32 bright stars nearest EPIC 211904757 in each campaign, same detector, excluding search footprints.')
 if SELECTION.is_file():
  pre=json.loads(SELECTION.read_bytes());pre.pop('utc');assert pre==manifest
 else:write(SELECTION,(json.dumps(dict(utc=stamp(),**manifest),indent=2)+'\n').encode())
 print('control selection',sha(SELECTION.read_bytes()),flush=True)
if __name__=='__main__':
 if len(sys.argv)>1:build_mask(sys.argv[1])
 choose()
