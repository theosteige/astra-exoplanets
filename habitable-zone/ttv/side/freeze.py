"""Read-only verifier and one-time seal for the adjacent-donor roster."""
from pathlib import Path
from datetime import datetime,timezone
import csv,gzip,json,hashlib,sys,collections
D=Path(__file__).resolve().parent
SEAL='PLAN.md roster.csv roles.csv.gz published.csv heads.json guards.json sources.json prior/local.json prior/doi_24.json prior/batches_12.json ranking.csv scenario.json ps1/summary_12.json scenes.json aliases_40.json stage.py rank.py guard.py aliases.py ps1.py novel.py batches.py scenario.py heads.py split.py freeze.py'.split()
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def verify(base=D):
 b=Path(base);h=digest(b/'allocation.json');a=load(b/'allocation.json')
 assert (b/'allocation.sha256').read_text()==h+'  allocation.json\n'
 assert set(a['sealed'])==set(SEAL)
 for n,v in a['sealed'].items():assert digest(b/n)==v,n
 with (b/'roster.csv').open()as stream:r={x['KIC']:x for x in csv.DictReader(stream)}
 with gzip.open(b/'roles.csv.gz','rt')as stream:s=list(csv.DictReader(stream))
 heads=load(b/'heads.json');seen=collections.defaultdict(set);counts=collections.Counter();g=load(b/'guards.json')
 assert len(r)==12 and len(s)==160 and len(heads)==12 and len(g['guards'])==33
 assert set(r)==set(heads)and len({(x['KIC'],x['quarter'])for x in s})==160
 for x in s:
  k=x['KIC'];v=r[k];q=int(x['quarter']);role=x['role'];j=heads[k];u=x['url'];m=j['metadata']
  assert role in ['train','test'] and 1<=q<=17 and v['source_id']==x['source_id'] and x['key']==k
  assert j['method']=='HEAD'and j['status']==200 and j['url']==u and x['etag']==m['ETag']
  assert x['expected']==m['Content-Length']and int(x['expected'])%2880==0 and m['Accept-Ranges']=='bytes'
  assert v['survey']=='background'and u.startswith('https://archive.stsci.edu/hlsps/kbonus-bkg/lcs/')and u.endswith(f'kic-{int(k):09d}_kepler_v1.0_lc.fits')
  seen[k,role].add(q);counts[v['category'],role]+=1
 assert counts=={('strict','train'):41,('strict','test'):24,('extension','train'):52,('extension','test'):30,('control','train'):8,('control','test'):5}
 for k,v in r.items():
  assert g['rows'][k]['ok']and g['rows'][k]['mutual']>150.0 and v['same']=='True'
  assert v['donor']not in r and v['select']=='True'and v['variable']=='False'
  assert (v['category']=='control')==(k=='5689121')
  train=seen[k,'train'];test=seen[k,'test'];both=train|test
  assert k==v['group']and both=={i for i,m in enumerate(v['mask'])if m=='1'}and not train&test
  assert train==set(map(int,v['train'].split()))and test==set(map(int,v['test'].split()))
  assert len(train)>=5 and len(test)>=3 and len(both)==int(v['nq'])and {min(both),max(both)}<=train
  assert float(v['closest'])>=4.5 and float(v['dk'])>-2.8 and float(v['R'])>0 and float(v['M'])>0
  if v['category']!='control':assert 0.<float(v['pmin'])<float(v['venus'])<float(v['mars'])<float(v['pmax'])
 return h
def seal():
 assert not (D/'allocation.json').exists()
 root=load(D/'sources.json')
 for name,v in root['local'].items():assert digest(D/name)==v
 for name,v in root['bonus'].items():assert digest(D.parent/'bonus'/name)==v
 for name,v in load(D/'guards.json')['guards'].items():
  if not name.startswith('manual_'):assert digest(D.parent/name)==v['sha256']
 obj=dict(utc=datetime.now(timezone.utc).isoformat(),kind='Kepler Q1-Q17 KBonus individual quarter binary tables with exact HTTP 206 only',discovery='101 role=train after timestamp and independent release',reserved='59 role=test sealed, further forecasts and release required',science=11,controls=1,brightening_controls=True,sealed={n:digest(D/n)for n in SEAL})
 (D/'allocation.json').write_text(json.dumps(obj,indent=1)+'\n')
 (D/'allocation.sha256').write_text(digest(D/'allocation.json')+'  allocation.json\n')
if __name__=='__main__':
 if sys.argv[1:]==['--seal']:seal()
 print('Verified',len(SEAL),verify())
