"""Reconcile static catalogs, public archive names and calibration history, without retrieving measurements."""
from design import *
import zipfile
from static_margin import limit
def store(path,record):
 if path.exists():
  assert read(path)==record
  return
 with path.open('x')as f:print(json.dumps(record,indent=1,allow_nan=False),file=f)
def collect():
 limit()
 base=D.parent.parent;repo=base/'astra-exoplanets/habitable-zone';older=D.parent/'fallback/portable'
 orig=read(older/'fallback_manifest.json');scores=read(older/'results/scores.json')
 assert digest(older/'results/scores.json')=='a9fbb4de4d049f87a3f78b198be0f36d03a31339bf5638d697811b082885e421'
 assert scores['controls_passed']==0 and not scores['retained']and not scores['calibrated']
 hist={n:digest(older/n)for n in ['fallback_manifest.json','results/scores.json','allocation.json','forecast/lock.json','REPORT.md','PLAN.md','PROTOCOL.md']}
 subset={k:scores[k]for k in ['controls_passed','controls_supported','retained','critical','draws','calibrated','lock']}
 subset['outcomes']=[dict(key=v['key'],KIC=v['KIC'],direction=v['sign'],kind=v['kind'],P=v['P'],events=v['events'],quarters=v['quarters'],z=v['same']['z'],p_quarter=v['same']['phase']['quarter']['p'],p_local=v['same']['phase']['local']['p'],passed=v['same']['passed'],opposite=v['opposite']['passed'],failed_checks=v['same']['fail'])for v in scores['results']]
 assert len(subset['outcomes'])==18 and all(not v['passed']and not v['opposite']for v in subset['outcomes'])
 store(D/'previous_run.json',dict(note='Separate previous calibration, never rescored or included in this tranche.',prior='ttv/fallback/portable',files=hist,findings=subset))
 paths=['ttv/opal/calendar.csv','ttv/eclipse/current.csv','refs/kepler/ks.csv.gz','refs/kepler/koi.csv.gz','refs/kepler/ps.csv.gz','refs/kepler/tce.csv.gz','astra-exoplanets/habitable-zone/reports/kepler_inner_guard/priority.json']
 refs={name:digest(base/name)for name in paths}
 assert refs['ttv/opal/calendar.csv']==digest(D/'calendar.csv')
 prior=read(D/'receipt_history.json')
 for name,h in prior['sources'].items():
  assert digest(repo/name)==h,name
 c={};groups={}
 for folder in ['objects','static']:
  for p in sorted((D/folder).glob('*.meta.json')):
   key=str(p.relative_to(D)).removesuffix('.meta.json')
   m=read(p);b=(D/key).read_bytes()
   assert sha(b)==m['sha256']and len(b)==m['bytes'] and '.fits'not in m['url']
   c[key]=m
 assert len([key for key in c if key.startswith('objects/')])==44
 key='static/godoy.csv';b=(D/key).read_bytes();assert key not in c
 c[key]=dict(url=read(D/'zenodo.json')['url'],sha256=sha(b),bytes=len(b),subset=True)
 for k in sorted(read(D/'local.json')['terms']):
  folder=D/'prior'/k;a=read(folder/'screen.json');raw=read(folder/'target.json')
  assert str(raw['basic_info']['tic_id'])==a['TIC'] and all(a['status'].values())
  assert not any(raw.get(k)for k in ('ctois','tois','planet_parameters','files')) and not any(a['nasa'].values())
  assert a['datacite']['n']==a['zenodo']['n']==0 and not a['json_tags']and not a['html_tags']
  receipts={}
  for p in sorted(folder.glob('*.meta.json')):
   name=p.name.removesuffix('.meta.json');b=(folder/name).read_bytes();m=read(p)
   assert sha(b)==m['sha256']and len(b)==m['n']
   receipts[name]=m
  assert len(receipts)==7 and set(a['status'])==set(receipts)
  groups[k]=dict(details=a,receipts=receipts)
 assert len(groups)==13
 # ExoFOP target page originals, including file metadata, retain verified digests
 # and are available in the working tree. The public package excludes the page bodies.
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as z:
  for k in sorted(c):z.writestr(k,(D/k).read_bytes())
  for k,v in sorted(groups.items()):
   for name in sorted(v['receipts']):
    if name in ('target.html','target.json'):continue
    z.writestr(f'prior/{k}/{name}',(D/'prior'/k/name).read_bytes())
  for p in sorted((D/'gaia').glob('*.json')):z.writestr('gaia/'+p.name,p.read_bytes())
 store(D/'sources.json',dict(external=refs,catalogs=c,gaia={p.name:digest(p)for p in sorted((D/'gaia').glob('*.json'))}))
 store(D/'prior_sources.json',groups)
 print('Verified static catalog members',len(c),'13 complete screens, archival bytes', (D/'catalogs.zip').stat().st_size)
if __name__=='__main__':collect()
