"""Freeze the Kepler allocation before any new photometry."""
from pathlib import Path
import gzip,datetime,hashlib,json,csv
D=Path('frontier')
sha=lambda b:hashlib.sha256(b).hexdigest()
digest=lambda p:sha(Path(p).read_bytes())
load=lambda p:json.loads(Path(p).read_text())
def save(p,obj):Path(p).write_text(json.dumps(obj,indent=1)+'\n')
SEAL='roster.csv roles.csv.gz published.csv PLAN.md sources.json local.json guards.json freeze.py inventory.py color_catalog.py census3.py neighbors.py controls.py files.py priority.py assign.py'.split()
def external():
 extra={}
 for n in ['ks.csv.gz','koi.csv.gz','input.tsv.gz','output.tsv.gz','ps.csv.gz','tce.csv.gz']:
  p=Path('../refs/kepler')/n;m=load(str(p)+'.meta')
  assert sha(gzip.decompress(p.read_bytes()))==m['sha256']
  extra[str(p)]=dict(file=digest(p),uncompressed=m['sha256'],url=m['url'])
 for p in ['sample.csv','singles/roster.csv','metadata.py','census.py','catalogs.py','availability.py','single_catalog.py']:
  extra[p]=dict(file=digest(p))
 for p,v in load(D/'guards.json').items():assert digest(p)==v['sha256']
 observations={}
 for p in [D/'gkr_red.tsv',*sorted((D/'cone').glob('*.csv')),*sorted((D/'lists').glob('*.xml'))]:
  meta=load(str(p)+'.meta.json');assert digest(p)==meta['sha256']
  observations[str(p.relative_to(D))]=meta
 assert len(observations)==235
 return dict(inputs=extra,observations=observations)
def verify(base=D):
 loadings=load(base/'sources.json')['observations']
 a=load(base/'allocation.json')
 assert set(a['sealed'])==set(SEAL)
 for n,h in a['sealed'].items():assert digest(base/n)==h,n
 signed=digest(base/'allocation.json')
 assert (base/'allocation.sha256').read_text()==signed+'  allocation.json\n'
 with open(base/'roster.csv')as f:r={int(v['KIC']):v for v in csv.DictReader(f)}
 with gzip.open(base/'roles.csv.gz','rt')as f:m=list(csv.DictReader(f))
 assert len(r)==220 and len(m)==3456 and len(set((v['KIC'],v['quarter'])for v in m))==3456
 roles={};seen={};controls=set()
 with open(base/'published.csv')as f:
  for v in csv.DictReader(f):
   if v['recover']=='True':controls.add(int(v['kepid']))
 assert len(controls)==7 and controls==set(k for k,t in r.items()if t['category']=='control')
 for v in m:
  k=int(v['KIC']);q=int(v['quarter']);row=r[k];g=int(row['group']);role=v['role']
  assert role in ('train','test')and q in range(1,18)and q in map(int,row[role].split())
  assert roles.setdefault((g,q),role)==role
  assert v['key'].startswith('kepler/public/lightcurves/'+f'{k:09d}'[:4]+f'/{k:09d}/kplr{k:09d}-')and v['key'].endswith('_llc.fits')
  assert v['inventory']==loadings[f'lists/list_{k}.xml']['sha256']
  seen.setdefault((k,role),set()).add(q)
 for k,v in r.items():
  assert float(v['kepler'])>60 and float(v['timing'])>180 and float(v['other'])>315
  for tag in ['train','test']:assert seen[k,tag]==set(map(int,v[tag].split()))
  assert seen[k,'train'].isdisjoint(seen[k,'test'])
  assert seen[k,'train']|seen[k,'test']|set(map(int,v['missing'].split()))=={i+1 for i,b in enumerate(v['st_quarters'])if b=='1'}
 for role,n,b in [('train',2442,1031328000),('test',1014,482371200)]:
  q=[v for v in m if v['role']==role]
  assert len(q)==n and sum(int(v['expected'])for v in q)==b
 return signed
if __name__=='__main__':
 import sys
 if 'seal'in sys.argv:
  assert not (D/'allocation.json').exists()and not (D/'acquired').exists()
  save(D/'sources.json',external())
  save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),kind='Q1-17 Kepler long cadence only, no TESS, K2 or timing observations',discovery='role=train after separate timestamp release',reserved='role=test sealed until a separate explicit forecast release, no discovery use',control_hosts=7,science_hosts=213,groups=218,brightening_control=True,sealed={n:digest(D/n)for n in SEAL}))
  (D/'allocation.sha256').write_text(digest(D/'allocation.json')+'  allocation.json\n')
 print('Verified',len(SEAL),verify())
