"""Verify the warm-star proposal using local metadata only, with no imports of data readers."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip,hashlib,json,sys,re,math,zipfile,io,datetime
import xml.etree.ElementTree as ET
from projection import project
from spatial_verifier import verify as verify_spatial
D=Path(__file__).resolve().parent
CTRL={'4138008':'Kepler-442 b','10604335':'Kepler-283 c','9002278':'Kepler-62 e'}
sha=lambda b:hashlib.sha256(b).hexdigest()
digest=lambda p:sha(Path(p).read_bytes())
load=lambda p:json.loads(Path(p).read_text())
def save(p,v):
 with p.open('x')as f:print(json.dumps(v,indent=1,allow_nan=False),file=f)
def read(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:return list(csv.DictReader(f))
def ids(s):return set(map(int,s.split()))
def index(p):return {v['KIC']:v for v in read(p)}
def validate_public(root):
 from fieldpack import check
 assert check(root)==13802368
 obj=lambda n:load(root/n)
 names=obj('local.json')['terms']
 assert set(names)=={k for k,v in index(root/'eligible.csv').items()if v['ranked']=='1'}
 assert all(not any(x.values())for x in obj('local.json')['hits'].values())
 checks=obj('priority.json')
 assert {q[0]for q in checks['queries'].values()}==set(names)
 assert not any(x['hits']for x in checks['sources'].values()) and len(checks['queries'])==52
 prior=obj('prior_sources.json');community=obj('community.json')
 assert len(prior)==13 and prior.keys()==names.keys()==community.keys()
 for k,x in prior.items():
  a=x['details'];u=community[k]
  assert all(a['status'].values())and not any(a['counts'].values())and not any(a['nasa'].values())
  assert not a['html_tags']and not a['json_tags']and not u['json_tag_fields_populated']and not u['html_tag_fields_populated']
  assert not u['confirmed']and not u['files']and a['html_ok']and a['zenodo']['n']==a['datacite']['n']==0
  assert a['TIC']==u['TIC']
  for page in ['target.html','target.json']:assert u[page]['sha256']==x['receipts'][page]['sha256']
 t=obj('sources.json')
 assert t['external']['ttv/opal/calendar.csv']==digest(root/'calendar.csv')
 m=t['catalogs'];cloud={}
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  for n,v in m.items():
   b=z.read(n);assert len(b)==v['bytes'] and sha(b)==v['sha256']
   if n.startswith('objects/'):
    assert v['url']=='https://stpubdata.s3.amazonaws.com/'and v['params']['list-type']=='2'
    d=ET.fromstring(b);assert d.findtext('{*}IsTruncated')=='false' and d.findtext('{*}Prefix')==v['params']['prefix']
    for u in d.findall('{*}Contents'):cloud[u.findtext('{*}Key')]=(int(u.findtext('{*}Size')),u.findtext('{*}ETag').strip('"'),v['sha256'])
   else:assert n.startswith('static/')and '.fits'not in v['url']
  for k,x in prior.items():
   for name,meta in x['receipts'].items():
    if name in ['target.json','target.html']:continue
    raw=z.read('prior/'+k+'/'+name);assert len(raw)==meta['n'] and sha(raw)==meta['sha256']
  for n,h in t['gaia'].items():assert sha(z.read('gaia/'+n))==h
  assert len(z.namelist())==len(m)+len(t['gaia'])+5*len(prior)
 inv=[{(v['KIC'],int(v['q'])):v for v in read(root/n)}for n in ['inventory.csv','pixel_inventory.csv']]
 assert len(inv[0])==355 and set(inv[0])==set(inv[1])
 for x in inv:
  for r in x.values():assert (int(r['bytes']),r['etag'],r['source'])==cloud[r['key']]
 assert obj('static_exclusions.json')['counts']=={'GaiaExoplanetCandidates':9595,'VariPlanetaryTransit':23,'NssTwoBodyOrbit':55420,'VariEclipsingBinary':11389}
 return inv
def early(root):
 obj=lambda n:load(root/n)
 assert len(obj('shield.json')['inputs'])==156 and len(index(root/'pairs.csv'))==46
 assert digest(root/'pairs.csv')=='998c97133388b21a11801fcdfd8d8c2d4337a645eae2bd670a303a803d42c038'
 assert len(obj('history.json')['targets'])==61
 h=obj('previous_run.json')['findings']
 assert h['calibrated']==False and h['controls_passed']==0 and len(h['outcomes'])==18 and not h['retained']
 assert all(not q['passed']and not q['opposite']for q in h['outcomes'])
 original=json.loads(gzip.decompress((root/'receipt.json.gz').read_bytes()))
 active=index(root/'object_scope.csv');blocked=set(obj('receipt_history.json')['blocked'])
 assert len(active)==22 and original.keys()==active.keys()
 assert set(active)&blocked==set(CTRL)
 assert not set(active)&set(obj('static_exclusions.json')['veto'])
 prior=index(root/'receipt.csv')
 assert sum(len(v['train'])for v in original.values())==271 and sum(len(v['test'])for v in original.values())==84
 for k,v in original.items():
  assert not v['missing']and ids(prior[k]['used'])==set(v['train']) and ids(prior[k]['test'])==set(v['test'])
  assert {a['QUARTER']for a in v['records']}==set(v['train']) and len(v['records'])==len(v['train'])
  assert not set(v['train'])&set(v['test'])
  if k in CTRL:
   t=obj('spent.json')['control'][k];assert t['name']==CTRL[k]and t['H']==v['test']and t['D']==v['train']
  else:
   x=obj('history.json')['targets'][k];assert x['survey']==v['survey']and not x['blocked']
   assert ids(x['train'])==set(v['train']) and ids(x['test'])==set(v['test'])
 return original
def validate(root):
 assert __debug__
 obj=lambda n:load(root/n)
 old=early(root);inv=validate_public(root);sgd,sgh=verify_spatial(root)
 roster=index(root/'roster.csv');sci=set(roster)-set(CTRL)
 roles=read(root/'roles.csv.gz')
 known=obj('spent.json')['control']
 ledger=json.loads(gzip.decompress((root/'ledger.json.gz').read_bytes()))
 assert set(roster)==set(ledger)=={v['KIC'] for v in read(root/'dispositions.csv')if v['approved']=='1'}
 assert 13<=len(sci)<=19 and set(known)==set(CTRL)
 assert {r['kepid']:r['kepler_name']for r in read(root/'controls.csv')}==CTRL
 assert len(read(root/'masks.csv'))==8 and set(v['kepid']for v in read(root/'masks.csv'))==set(CTRL)
 assert not obj('static_exclusions.json')['veto']
 look={'isolated':index(root/'eligible.csv'),'wave1':index(root/'spatial/screen.csv'),'wave2':index(root/'spatial/screen.csv')}
 shields=[index(root/p/'shield.csv')for p in ['.','spatial']]
 denied=defaultdict(set)
 for r in read(root/'owner_veto.csv'):
  if r['exclude']=='1':denied[r['KIC']]|=ids(r['coobserved'])
  else:assert float(r['lower_bound'])>125.
 seen=set();pred=Counter()
 for k,v in roster.items():
  d,h=ids(v['train']),ids(v['test'])
  assert not d&h and d<=set(old[k]['train']) and h<=set(old[k]['test'])
  assert ledger[k]==project(old[k],d,h)
  assert v['survey']==old[k]['survey']
  if k in CTRL:
   assert v['control']==CTRL[k] and not h and d==set(known[k]['D']) and v['science']=='0'
  else:
   assert v['science']=='1'and not v['control'] and 8<=len(d)<=13 and 3<=len(h)<=4
   a=look[v['source']][k]
   assert a['ranked']=='1'and not a['preflight'] and float(v['pmax'])>float(v['pmin'])>0.
   assert float(a['lo'])==float(v['pmin'])and float(a['hi'])==float(v['pmax'])
   assert v['TIC']==a['TIC'] and v['GaiaDR3']==a['GaiaDR3']
   if v['source']=='isolated':
    assert d==ids(a['train'])and h==ids(a['test'])and not denied[k]&(d|h)
    assert float(a['closest_active'])>125.
   else:
    assert d=={q for j,q in sgd if j==k} and h=={q for j,q in sgh if j==k}
   guard=shields[int(v['source']!='isolated')][k]
   assert guard['conflict']=='0' and min(float(guard[z])for z in ['kepler','peer','next_kepler','adjacent'])>125.
   assert float(guard['timing'])>180. and float(guard['other'])>400.
  for label,js in [('train',d),('test',h)]:
   pred[label]+=len(js)
   assert js=={int(m['quarter'])for m in roles if m['KIC']==k and m['role']==label}
 for r in roles:
  k=r['KIC'];q=int(r['quarter']);key=k,q;role=r['role']
  assert key not in seen and k in roster and q in ids(roster[k][role]) and role in ('train','test')
  seen.add(key)
  y=inv[0][key];assert (r['key'],r['expected'],r['etag'])==(y['key'],y['bytes'],y['etag'])
  assert r['tpf_key']==inv[1][key]['key']
  if role=='train':
   v=next(x for x in ledger[k]['records']if x['QUARTER']==q)
   assert v['sha256']==r['seen_sha']and int(y['bytes'])==v['bytes']and int(k)==v['KEPLERID']and q not in old[k]['test']
  else:assert not r['seen_sha']and k in sci and q not in old[k]['train']
 for role,n in pred.items():
  record=obj('summary.json')[role]
  assert record['count']==n and record['bytes']==sum(int(v['expected'])for v in roles if v['role']==role)
 assert len(seen)==len(roles)==sum(pred.values())
 x=obj('injection_plan.json');assert len(x['plans'])==8 and len(x['swaps'])==min(6,len(sci)-8)
 keys={str(v['KIC'])for v in x['plans']}
 assert len(keys)==8 and not keys&set(x['swaps'])
 for v in x['plans']:
  k=str(v['KIC']);assert k in sci and .0<v['Rp']<=2.450001
  assert float(roster[k]['pmin'])<v['P']<float(roster[k]['pmax'])
 for k,q in x['swaps'].items():assert k in sci and set(q)<set(ledger[k]['train'])
 from control_scope import validate as spent
 spent(root)
 return pred
def members(root):
 names=load(root/'materials.json')
 assert names and names==sorted(set(names))
 assert all(not Path(n).is_absolute()and '..'not in Path(n).parts for n in names)
 return names+['materials.json']
def verify(root=D):
 assert __debug__
 v=load(root/'allocation.json');h=digest(root/'allocation.json')
 assert (root/'allocation.sha256').read_text()==h+'  allocation.json\n'
 assert set(v['sealed'])==set(members(root))
 for n,expected in v['sealed'].items():
  p=root/n;assert p.is_file()and not p.is_symlink()and digest(p)==expected,n
 assert dict(validate(root))==v['counts']
 return h
def seal():
 assert __debug__ and all(not (D/n).exists()for n in ('allocation.json','release.json','derived','tests','results','scan','forecast'))
 names=members(D)
 for n in names:assert (b'/'+b'Users/')not in (D/n).read_bytes(),n
 counts=validate(D)
 a=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Train rows only after independent remote verification. Previously seen whole-quarter DR25 hashes, discovery and calibration only. No partial-host caches, test arrays, pixels, TESS or other data.',counts=dict(counts),sealed={n:digest(D/n)for n in names})
 save(D/'allocation.json',a)
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(members(D)),load(D/'allocation.json')['counts'])
