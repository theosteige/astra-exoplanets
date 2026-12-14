"""Freeze the complete first-look search and the preselected holdout tests, offline."""
from test_lock import *
from prior_tag_review import review
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def collect(final=True):
 audit();signs()
 assert review(D/'prior')==load(D/'prior_review.json')
 assert not (D/'tests').exists()and not (D/'unlock.json').exists()
 inputs=set(SEAL)|set("""allocation.json allocation.sha256 release.json receipts.jsonl.gz verify_score.py test_score.py reserve.py
 family.py calibrate_score.py calibration_test.json test_lock.py prior_tag_review.py prior_review.json community.json
 challenge.py challenge.csv challenge.json.gz shortlist.json evidence.csv.gz positive.json explored.py diagnose.py register.py
 host_meta.py static/host_schema.csv static/host_schema.csv.meta.json static/host_ap.csv static/host_ap.csv.meta.json stellar/nea.html.meta.json 
 stellar_audit.py stellar_audit.json inner_density.py inner.json
 discovery.log audit.log controls_scan.log scan_first.log scan_second.log first.log evidence.log first.csv.gz promote.log inj.log positive.log
 challenge.log clock.log diag.log calibration.log family.log inner.log stellar_audit.log prior.log host_meta.log""".split())
 if final:inputs|={'PROTOCOL.md','DENSITY.md'}
 entries=[('scan','*.json',98),('cal_scan','*.json',6),('derived','*.json',104),('diag','*.json',21),('clock','*/prediction.json',21),('injected','*.json',18)]
 for name,glob,count in entries:
  ps=sorted((D/name).glob(glob))
  assert len(ps)==count,(name,len(ps),count)
  for p in ps:inputs.add(str(p.relative_to(D)))
 assert {p.parent.name for p in (D/'prior').glob('*/screen.json')}==set('11449625 1864065 3967326 5857267 7369973 8172100 8745800 9271644 9787456'.split())
 for d in sorted((D/'prior').glob('*/screen.json')):
  v=load(d);assert v['html_ok']and all(v['status'].values())and not v['zenodo']['n']
  inputs.add(str(d.relative_to(D)))
  files=sorted(d.parent.glob('*.meta.json'))
  assert len(files)==7
  for p in files:
   raw=p.with_suffix('').with_suffix('');assert digest(raw)==load(p)['sha256']
   inputs.add(str(p.relative_to(D)))
 for p in inputs:
  item=D/p
  assert item.is_file()and (b'/'+b'Users/') not in item.read_bytes(),p
 return inputs
def seal():
 f=D/'forecast';assert not f.exists()
 inputs=collect();cases=family()
 assert sum(len(x[0]['test'])for x in cases.values())==44
 f.mkdir();save(f/'family.json',cases);inputs.add('forecast/family.json')
 obj=dict(utc=utc(),allocation=LOCK,discovery_commit=REMOTE,scope='Exactly 44 Kepler DR25 long-cadence files. Six dimmings, nine sign controls, an interleaved half-period timing check counted in the family, six known positives. Require independent remote confirmation before any release.',files=[v['key']for g in cases.values()for v in g[0]['test']],inputs={p:digest(D/p)for p in sorted(inputs)})
 save(f/'lock.json',obj);h=digest(f/'lock.json')
 with (f/'lock.sha256').open('x')as fp:print(h+'  lock.json',file=fp)
 assert verify_test()[0]==h
 print(h,len(inputs),obj['utc'])
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 elif len(sys.argv)==1:print('Partial audit',len(collect(False)))
 else:raise ValueError(sys.argv)
