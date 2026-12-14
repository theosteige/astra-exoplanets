"""Freeze or verify only the short-visit Kepler photographic allocation."""
from pathlib import Path
import gzip,csv,io,json,hashlib,datetime,sys,zipfile,re
D=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
digest=lambda p:sha(Path(p).read_bytes())
load=lambda p:json.loads(Path(p).read_text())
def save(p,obj):Path(p).write_text(json.dumps(obj,indent=1)+'\n')
def read(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:return list(csv.DictReader(f))
SEAL='PLAN.md freeze.py openings.py static.py aliases.py metadata_fetch.py metadata.csv prior_kics.json known_ids.json inventory.csv cones.json guards.py guards.csv guards.json motion.py design.py roster.csv roles.csv.gz alerts.csv published.csv controls.py controls.csv control_clocks.csv discovery.py prior.py local.json sources.json catalogs.zip'.split()
def external():
 inputs={};metadata={};src=D.parent
 for n in ['ks.csv.gz','input.tsv.gz','output.tsv.gz','tempered.tsv.gz','koi.csv.gz','tce.csv.gz','ps.csv.gz']:
  f=src.parent/'refs/kepler'/n;meta=load(str(f)+'.meta')
  assert sha(gzip.decompress(f.read_bytes()))==meta['sha256']
  inputs['REFS/'+n]=dict(sha256=digest(f),public=meta)
 for n in ['ridge/periphery.py','ridge/photo_q.py','ridge/inherited.json','ridge/guard_extra.json','census.py','frontier/inventory.py','frontier/census3.py','frontier/color_catalog.py','frontier/gkr_red.tsv','frontier/roster.csv','frontier/published.csv']:
  inputs['TTV/'+n]=dict(sha256=digest(src/n))
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as f:
  for folder in ['objects','field']:
   for p in sorted((D/folder).glob('*.meta.json')):
    n=p.name.removesuffix('.meta.json');k=folder+'/'+n;m=load(p)
    b=(D/k).read_bytes();assert sha(b)==m['sha256']
    f.writestr(k,b);metadata[k]=m
 assert len(metadata)==129
 return dict(inputs=inputs,metadata=metadata)
def verify(base=D):
 assert __debug__
 a=load(base/'allocation.json');assert set(a['sealed'])==set(SEAL)
 for n,h in a['sealed'].items():assert digest(base/n)==h,n
 h=digest(base/'allocation.json')
 assert (base/'allocation.sha256').read_text()==h+'  allocation.json\n'
 z=load(base/'sources.json')['metadata']
 with zipfile.ZipFile(base/'catalogs.zip')as f:
  assert set(f.namelist())==set(z)and len(z)==129
  for n in z:assert sha(f.read(n))==z[n]['sha256']
 inv={(r['KIC'],r['quarter']):r for r in read(base/'inventory.csv')}
 targets={r['KIC']:r for r in read(base/'roster.csv')};q=read(base/'roles.csv.gz')
 assert len(inv)==449 and len(targets)==113 and len(q)==437 and len({(v['KIC'],v['quarter'])for v in q})==437
 assert set(r[0]for r in inv)-set(targets)=={'4730040','9817857','8837541'}
 controls=read(base/'controls.csv');assert len(controls)==7
 for c in controls:
  assert c['KIC']not in targets and set(c['quarter_subset'].split())<set(c['full_train'].split())and len(c['quarter_subset'].split())==4
 assert {c['KIC']for c in controls}=={p['kepid']for p in read(base/'control_clocks.csv')if p['recover']=='True'}
 priors=read(base/'published.csv');assert len(priors)==1 and priors[0]['kepid']=='5868793'and priors[0]['recover']=='False'
 assert len(read(base/'alerts.csv'))==15
 for k,r in targets.items():
  assert float(r['kepler'])>120. and float(r['timing'])>180. and float(r['other'])>315. and float(r['peer'])>120.
  assert not int(r['conflict']) and r['TIC'].isdigit()and r['dr4'].isdigit() and r['2MASS']
  train=set(map(int,r['train'].split()));test=set(map(int,r['test'].split()))
  valid={int(a[1])for a in inv if a[0]==k}
  assert min(valid)in train and max(valid)in train and train|test==valid and train.isdisjoint(test)
  assert len(train)>=2 and len(test)>=1
  assert valid|set(map(int,r['missing'].split()))=={j+1 for j,v in enumerate(r['mask'])if v=='1'}
  for t,w in [('train',train),('test',test)]:assert {int(v['quarter'])for v in q if v['KIC']==k and v['role']==t}==w
 for v in q:
  k=v['KIC'];y=v['quarter'];r=inv[k,y]
  assert k in targets and v['role']in ('train','test')
  assert 1<=int(y)<=17 and r['bytes']==v['expected'] and r['key']==v['key']
  assert v['inventory']==r['header_sha256']==z[f'objects/{k}.xml']['sha256']
  mid=k.zfill(9);assert re.fullmatch(f'kepler/public/lightcurves/{mid[:4]}/{mid}/kplr{mid}-[0-9]{{13}}_llc[.]fits',v['key'])
 for role,n,b in [('train',290,127157760),('test',147,66409920)]:
  w=[v for v in q if v['role']==role];assert len(w)==n and sum(int(v['expected'])for v in w)==b
 return h
if __name__=='__main__':
 if sys.argv[1:]==['seal']:
  assert not any((D/n).exists()for n in ['allocation.json','derived','release.json','reserve','catalogs.zip'])
  save(D/'sources.json',external())
  save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),kind='Kepler short-season targets, archive Q1-17 long cadence only',nscience=113,discovery='290 role=train upon independent remote seal only',reserved='147 role=test stay untouched unless later individually registered and released',controls='Kepler-1582 b in science discovery prior to masking, seven previously inspected truncated controls with no new measurements, both signs and insertions',sealed={n:digest(D/n)for n in SEAL}))
  (D/'allocation.sha256').write_text(digest(D/'allocation.json')+'  allocation.json\n')
 print('Verified',len(SEAL),verify())
