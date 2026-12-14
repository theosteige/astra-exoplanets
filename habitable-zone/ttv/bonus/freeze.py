"""Read-only verifier by default, usable in the relocated signed folder."""
from pathlib import Path
from datetime import datetime,timezone
import csv,gzip,json,hashlib,sys,collections
D=Path(__file__).resolve().parent
SEAL='PLAN.md roster.csv roles.csv.gz published.csv heads.json range.json aggregate.json calendar.json guards.json sources.json local.json control_choices.csv tic_aliases.csv power.json split.py priority.py opportunity.py assess_meta.py public_meta.py power.py freeze.py'.split()
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def verify(base=D):
 b=Path(base)
 h=digest(b/'allocation.json')
 assert (b/'allocation.sha256').read_text()==h+'  allocation.json\n'
 a=load(b/'allocation.json');assert set(a['sealed'])==set(SEAL)
 for p,expected in a['sealed'].items():assert digest(b/p)==expected,p
 with (b/'roster.csv').open() as f:r={x['KIC']:x for x in csv.DictReader(f)}
 with gzip.open(b/'roles.csv.gz','rt') as f:s=list(csv.DictReader(f))
 heads=load(b/'heads.json');seen=collections.defaultdict(set);counts=collections.Counter()
 assert len(r)==34 and len(s)==505 and len(heads)==82
 assert set(heads)=={x['key']for x in s}and len({(x['KIC'],x['quarter'])for x in s})==505
 for x in s:
  k=x['KIC'];v=r[k];q=int(x['quarter']);role=x['role'];j=heads[x['key']];u=x['url'];m=j['metadata']
  assert role in ['train','test'] and 1<=q<=17 and v['source_id']==x['source_id']
  assert j['method']=='HEAD' and j['status']==200 and j['url']==u and x['etag']==m['ETag']
  assert x['expected']==m['Content-Length'] and int(x['expected'])%2880==0 and m['Accept-Ranges']=='bytes'
  if v['survey']=='apex':
   assert u.startswith('https://archive.stsci.edu/hlsps/kbonus-apexba/lightcurves/') and u.endswith('gaia-edr3-'+x['source_id']+f'-q{q:02d}_kepler_v1.0_lc.fits')
  else:
   assert v['survey']=='background' and u.startswith('https://archive.stsci.edu/hlsps/kbonus-bkg/lcs/') and u.endswith(f'kic-{int(k):09d}_kepler_v1.0_lc.fits')
  seen[k,role].add(q);counts[v['category'],role]+=1
 assert counts=={('strict','train'):151,('strict','test'):85,('extension','train'):108,('extension','test'):59,('control','train'):66,('control','test'):36}
 for k,v in r.items():
  train=seen[k,'train'];test=seen[k,'test'];both=train|test
  assert k==v['group']and both=={i for i,m in enumerate(v['mask'])if m=='1'}and not train&test
  assert train==set(map(int,v['train'].split()))and test==set(map(int,v['test'].split()))
  assert len(train)>=5 and len(test)>=3 and len(both)==int(v['nq'])and {min(both),max(both)}<=train
  assert float(v['prior_distance'])>120. and float(v['R'])>0 and float(v['M'])>0
  if v['category']!='control':assert 0.<float(v['pmin'])<float(v['venus'])<float(v['mars'])<float(v['pmax'])
 return h
def seal():
 assert not (D/'allocation.json').exists()
 refs={}
 for name in ['ks.csv.gz','koi.csv.gz','tce.csv.gz','ps.csv.gz']:
  p=D.parent.parent/'refs/kepler'/name;rec=load(p.with_name(p.name+'.meta'))
  assert hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()==rec['sha256']
  refs[name]=dict(digest=digest(p),uncompressed=rec['sha256'],url=rec['url'])
 for p,r in load(D/'guards.json').items():assert digest(D.parent/p)==r['sha256'],p
 for p,r in load(D/'sources.json').items():assert digest(D/p)==r['sha256'],p
 for p in ['census.py','single_catalog.py','frontier/census3.py']:
  refs[p]=dict(digest=digest(D.parent/p))
 obj=dict(utc=datetime.now(timezone.utc).isoformat(),kind='Kepler Q1-Q17 KBonus individual quarters. Strict 206 byte ranges only.',discovery='325 role=train after independent timestamp and release',reserved='180 role=test sealed, require independent forecast and release',science=28,controls=6,brightening_control=True,sealed={p:digest(D/p)for p in SEAL},external=refs)
 (D/'allocation.json').write_text(json.dumps(obj,indent=1)+'\n')
 (D/'allocation.sha256').write_text(digest(D/'allocation.json')+'  allocation.json\n')
if __name__=='__main__':
 if sys.argv[1:]==['--seal']:seal()
 print('Verified',len(SEAL),verify())
