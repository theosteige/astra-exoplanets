"""Standalone allocation verifier. Structural metadata and prior D digests only."""
from pathlib import Path
from collections import Counter
import sys,csv,json,gzip,io,itertools,hashlib,datetime,re,zipfile
import xml.etree.ElementTree as ET
D=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
digest=lambda p:sha(Path(p).read_bytes())
load=lambda p:json.loads(Path(p).read_text())
def save(p,v):
 with p.open('x')as f:print(json.dumps(v,indent=1,allow_nan=False),file=f)
def read(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:return list(csv.DictReader(f))
SEAL="""PLAN.md aggregate.py aliases.json alignment.py bench.log
bench.py calendar.csv catalogs.zip census.log census.py
checkpoint.py collect.py community.json cones3.json control_catalog.csv
control_planets.csv controls.csv cross.csv cross.log cross.py
design.py diagnostic.py discovery.py engine.py estimates.csv
evidence.py expected.log expected.py field.csv field_guard.csv
filtering.py forecasts.csv.gz freeze.py gaia.log gaia_binaries.csv
gaia_catalogs.json gaia_index.py gaia_period.py gaia_static.py gavo.log
gavo.py history.json identity.csv identity.py injection_design.py
injection_plan.json inspect_prior.py inventory.csv inventory.json ledger.json.gz
local.json masks.csv mast_tic.log mast_tic.py match.log
match.py metadata.csv.gz metadata_fetch.py neighbor_shield.csv nss.log
nss.py object_scope.csv objects.log objects.py pairs.csv
parent_receipts.py period_links.csv pixel_inventory.csv pixels.log pixels.py
placement.csv placement.log placement.py preflight_failures.log prior_live.log
prior_live.py prior_sources.json priority.json priority.log priority.py
proj.csv receipt.csv receipt.json.gz receipt.log recovery.py
requirements.txt roles.csv.gz roster.csv scan.py scene.log
scene.py screen.csv screen.log screen.py shield.csv
shield.json shield.log shield.py shield_run.log sources.json
summary.json survey_metadata.py tce.csv tic.csv train.c
warning.csv""".split()
CTRL={'6444896':'Kepler-1649 c','8120608':'Kepler-186 f','10027247':'Kepler-1229 b','6497146':'Kepler-438 b'}
ACTIVE='7341653'
def validate(root):
 obj=lambda n:load(root/n)
 rows=lambda n:read(root/n)
 table=lambda n:{v['KIC']:v for v in rows(n)}
 a=table('roster.csv');b=table('screen.csv');shield=table('shield.csv')
 sci={k for k,r in a.items()if int(r['science'])}
 assert len(sci)==29 and len(a)==34 and set(a)==sci|set(CTRL)|{ACTIVE}
 assert len(b)==60 and {k for k,v in b.items()if v['ranked']=='1'and not v['preflight']}==sci|{ACTIVE}
 assert set(CTRL)=={k for k,v in a.items()if v['control']}
 assert len(obj('shield.json')['inputs'])==149
 blocked=set(obj('history.json')['blocked'])
 assert not (sci|{ACTIVE})&blocked
 assert len(rows('field.csv'))==1334 and len(rows('period_links.csv'))==35
 assert not any(v['primary']=='1'for v in rows('period_links.csv'))
 assert not {v['host']for v in rows('neighbor_shield.csv')if int(v['conflict'])}&(sci|{ACTIVE})
 p=obj('prior_sources.json');assert set(p)==sci|{ACTIVE}
 for k,v in p.items():
  report=v['details'];assert all(report['status'].values())and len(v['receipts'])==7
  assert report['html_ok']and not any(report['local'].values())and not any(report['nasa'].values())
  assert not report['tce']and not report['planet_fields'] and not report['counts']['tois']and not report['counts']['ctois']
  assert not report['zenodo']['n'] and report['datacite']['n']==int(k==ACTIVE)
  assert report['TIC']==a[k]['TIC']and str(report['KIC'])==k
  assert all(r['ftype']=='Image'and 'Robo-AO'in r['fdesc']for r in report['files'])
  assert report['counts']['files']==(2 if k in {'5442725','5002836','10647081'}else 0)
  assert report['names'].startswith('TIC '+a[k]['TIC'])
  assert all(h['receipts'][f]['sha256']==obj('community.json')[k][f]['sha256']for h in [v]for f in ('target.json','target.html'))
 u=obj('priority.json')['sources'];assert not u['H']['hits']and {q['KIC']for q in u['exo']['hits']}=={ACTIVE}
 assert len(u['sky']['hits'])==1 and '2460251.8685007' in u['sky']['hits'][0]['fragment']
 role=rows('roles.csv.gz');assert len(role)==524
 assert Counter(v['role']for v in role)=={'train':413,'test':111}
 assert len({(v['KIC'],int(v['quarter']))for v in role})==len(role)==len({v['key']for v in role})
 assert sum(int(v['expected'])for v in role if v['role']=='train')==177220800
 assert digest(root/'ledger.json.gz')==digest(root/'receipt.json.gz')
 prior=json.loads(gzip.decompress((root/'ledger.json.gz').read_bytes()));assert set(prior)==set(a)
 for k,r in a.items():
  d=prior[k];t=list(map(int,r['train'].split()));h=list(map(int,r['test'].split()))
  assert not d['missing'] and d['survey']=='kepler' and d['train']==t and not set(t)&set(h)
  assert (set(d['test'])==set(h)and len(h)>=3 and len(t)>=10)if k in sci else not h
  assert re.fullmatch('[0-9a-f]{64}',d['npz']) and float(r['pmax'])>float(r['pmin'])>10.
  if k in CTRL:
   assert r['control']==CTRL[k]and not int(r['variability'])
  else:
   assert not r['control']and int(r['variability'])==int(k==ACTIVE)
   assert r['train']==b[k]['train']and not int(shield[k]['conflict'])
   if k in sci:assert r['test']==b[k]['test']
   assert r['tess_flag']==shield[k]['tess_flag']
   assert r['pmin']==b[k]['lo']and r['pmax']==b[k]['hi']
  for s,x in [('train',t),('test',h)]:assert [int(v['quarter'])for v in role if v['KIC']==k and v['role']==s]==x
 assert {v['kepid']:v['kepler_name']for v in rows('controls.csv')}==CTRL
 assert len(rows('masks.csv'))==9 and {r['kepid']for r in rows('masks.csv')}==set(CTRL)
 assert all(a[k]['tess_flag']=='1'for k in ('5002836','10647081'))
 m=obj('sources.json')['catalogs'];assert len(m)==83
 cloud={}
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  for key,meta in m.items():
   raw=z.read(key);assert len(raw)==meta['bytes'] and sha(raw)==meta['sha256']
   if key.startswith('objects/'):
    assert meta['url']=='https://stpubdata.s3.amazonaws.com/'and meta['params']['list-type']=='2'
    doc=ET.fromstring(raw);assert doc.findtext('{*}IsTruncated')=='false' and doc.findtext('{*}Prefix')==meta['params']['prefix']
    for y in doc.findall('{*}Contents'):cloud[y.findtext('{*}Key')]=(int(y.findtext('{*}Size')),y.findtext('{*}ETag').strip('"'),meta['sha256'])
   else:assert key.startswith('static/')and '.fits'not in meta['url']
  for k,v in p.items():
   for name,meta in v['receipts'].items():
    if name in ('target.json','target.html'):continue
    raw=z.read('prior/'+k+'/'+name);assert len(raw)==meta['n']and sha(raw)==meta['sha256']
  assert len(z.namelist())==len(m)+5*len(p)
 inventories=[{(v['KIC'],int(v['q'])):v for v in rows(n)}for n in ['inventory.csv','pixel_inventory.csv']]
 assert len(inventories[0])==543 and set(inventories[0])==set(inventories[1])
 for x in inventories:
  for v in x.values():assert cloud[v['key']]==(int(v['bytes']),v['etag'],v['source'])
 for y in role:
  k=y['KIC'];q=int(y['quarter']);s=(k,q)
  v=inventories[0][s];assert (y['key'],y['expected'],y['etag'])==(v['key'],v['bytes'],v['etag'])
  assert y['tpf_key']==inventories[1][s]['key']
  if y['role']=='train':
   u=next(v for v in prior[k]['records']if v['QUARTER']==q);assert y['seen_sha']==u['sha256']and u['KEPLERID']==int(k)
  else:assert not y['seen_sha']and k in sci
 j=obj('injection_plan.json');assert len(j['plans'])==8 and len(j['swaps'])==6
 assert not (set(j['swaps'])&{str(u['KIC'])for u in j['plans']})
 for u in j['plans']:
  k=str(u['KIC']);assert k in sci and u['D']>=7 and u['H']>=3 and 0.<u['Rp']<=1.6
  assert float(a[k]['pmin'])<u['P']<float(a[k]['pmax']) and u['d']*u['amplitude']<=.012*u['P']
 for k,q in j['swaps'].items():assert k in sci and set(q)<set(prior[k]['train'])
def verify(root=D):
 assert __debug__
 q=load(root/'allocation.json');assert set(q['sealed'])==set(SEAL)
 for n,h in q['sealed'].items():assert digest(root/n)==h,n
 h=digest(root/'allocation.json');assert (root/'allocation.sha256').read_text()==h+'  allocation.json\n'
 validate(root);return h
def seal():
 assert not any((D/n).exists()for n in ['allocation.json','allocation.sha256','release.json','derived','tests'])
 assert len(set(SEAL))==len(SEAL)
 validate(D)
 for n in SEAL:assert (D/n).is_file()and (b'/'+b'Users/')not in (D/n).read_bytes(),n
 save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Exact 413 original Kepler D files only after remote release. 29 science hosts, 4 known planet controls and one variability control. All 111 H entries and all other observations, pixels and other instruments are closed.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'allocation.json')['utc'])
