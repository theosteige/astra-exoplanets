"""No network access. Register the full analysis, roles and forecasts after the training runs."""
from test_lock import *
from prior_review import review
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def collect(final=True):
 audit();signs()
 assert review(D/'prior')==load(D/'prior_review.json')
 assert not (D/'tests').exists()and not (D/'unlock.json').exists()
 inputs=set(SEAL)|set("""allocation.json allocation.sha256 release.json receipts.jsonl.gz verify_score.py test_score.py reserve.py
 family.py calibrate_score.py calibration_test.json test_lock.py prior_live.py prior.py prior_review.py prior_review.json local.json
 promote.py shortlist.csv potential.py prospects.csv register.py opportunity.py opportunity.csv positive.py
 evidence.py evidence.csv.gz diagnose.py clock.py challenge.py metadata_fetch.py inspect_prior.py""".split())
 if final:inputs|={'PROTOCOL.md','positive.json'}
 entries=[('scan','*.json',10),('derived','*.json',10),('diag','*.json',9),('clock','*/prediction.json',16),('clock','*/grid.csv.gz',16),('challenge','*.json',6),('injected','*.json',10)]
 if final:entries.append(('cal_scan','*.json',6))
 for name,glob,count in entries:
  ps=sorted((D/name).glob(glob))
  assert len(ps)==count,(name,len(ps),count)
  for p in ps:inputs.add(str(p.relative_to(D)))
 assert {p.parent.name for p in (D/'prior').glob('*/screen.json')}=={'8036287','8228998','9508904','2970670'}
 for d in sorted((D/'prior').glob('*/screen.json')):
  v=load(d);assert v['html_ok']and all(v['status'].values())and not v['local']and not v['zenodo']['n']
  inputs.add(str(d.relative_to(D)))
  files=sorted(d.parent.glob('*.meta.json'))
  assert len(files)==7
  for p in files:
   raw=p.with_suffix('').with_suffix('');assert digest(raw)==load(p)['sha256']
   inputs.add(str(p.relative_to(D)))
 for p in inputs:
  item=D/p
  assert item.is_file()and (b'/'+b'Users/') not in item.read_bytes(),p
 if final:
  o=load(D/'positive.json');assert len(o['controls'])==6 and len(o['injections'])==10
  for c in o['controls']:
   v=load(D/f"cal_scan/{c['tag']}.json")
   assert v['allocation']==LOCK and v['arrays']==load(D/f"derived/{c['kic']}.json")['array_sha256']
  for c in o['injections']:
   v=load(D/f"injected/{c['KIC']}.json")
   assert v['plan']==digest(D/'injection_plan.json') and v['photometry']==load(D/f"derived/{c['KIC']}.json")['array_sha256']
 return inputs
def seal():
 f=D/'forecast';assert not f.exists()
 inputs=collect();cases=family()
 assert sum(len(x[0]['test'])for x in cases.values())==19
 f.mkdir();save(f/'family.json',cases);inputs.add('forecast/family.json')
 obj=dict(utc=utc(),allocation=LOCK,discovery_commit=REMOTE,scope='Exactly 19 Kepler DR25 long-cadence prefixes, using 206 and prior header hashes. Five dimmings, nine sign controls, two previously known positives, one non-advancing descriptive prediction. Independent remote confirmation before release.',files=[v['key']for g in cases.values()for v in g[0]['test']],inputs={p:digest(D/p)for p in sorted(inputs)})
 save(f/'lock.json',obj);h=digest(f/'lock.json')
 with (f/'lock.sha256').open('x')as fp:print(h+'  lock.json',file=fp)
 assert verify_test()[0]==h
 print(h,len(inputs),obj['utc'])
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 elif len(sys.argv)==1:print('Partial audit',len(collect(False)))
 else:raise ValueError(sys.argv)
