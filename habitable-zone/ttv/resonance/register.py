"""Register the complete verification family before any additional measurement."""
from test_lock import *
from freeze import save
import datetime,sys
def collect(root=D):
 assert not (root/'tests').exists()and not (root/'unlock.json').exists()
 inputs=set(SEAL)|set("""allocation.json allocation.sha256 release.json recovery.jsonl.gz verify_inputs.py
 coverage_omission.py failed_first.log omit_only.json zero_safe.py ranking.py checkpoint.py activity.py activity.json follow.py
 injection_summary.py injection_rows.csv discovery_grids.csv control_rows.csv first.csv.gz first_controls.json first_stress.csv first_detail.json.gz
 evidence.csv.gz evidence_controls.json evidence_stress.csv evidence_detail.json.gz follow.json
 prior_tag_review.py prior_review.json retry_zenodo.py prior_11046025_first.json prior_12066569_first.json prior_12066569_second.json
 clock.py family.py verify_score.py test_score.py test_lock.py reserve.py register.py sensitivity.py sensitivity.json calibrate.py calibration.json
 PLAN.md PROTOCOL.md discovery.log pilot.log search2.log omission.log first.log first_stress.log validated.log evidence.log stress.log
 inject.log injection_summary.log prior_tags.log follow.log family.log calibration.log clock.log sensitivity.log
 prior_11176127.log prior_2.log prior_3.log prior_4.log prior_5.log prior_8229458.log prior_9775938.log retry.log""".split())
 for name,count in [('scan',86),('derived',86),('positive',18),('negative',18),('clock',18)]:
  parts=sorted((root/name).glob('*.json'));assert len(parts)==count
  inputs.update(str(p.relative_to(root))for p in parts)
 screens=sorted((root/'prior').glob('*/screen.json'));assert len(screens)==10
 for p in screens:
  inputs.add(str(p.relative_to(root)))
  for v in load(p)['status']:
   path=p.parent/(v+'.meta.json');assert digest(p.parent/v)==load(path)['sha256']
   inputs.add(str(path.relative_to(root)))
 for n in inputs:assert (root/n).is_file()and (b'/'+b'Users/')not in (root/n).read_bytes(),n
 return inputs
def seal():
 assert not (D/'forecast').exists()
 inputs=collect()
 history(D);a=calculate(D)
 f=D/'forecast';f.mkdir();save(f/'family.json',a)
 inputs.add('forecast/family.json')
 q=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),allocation=LOCK,discovery_commit=REMOTE,scope='Only 49 named DR25 long-cadence files after separate independent release. Twelve signed tests and six previously known positive controls, 14 distinct directions, no other visits, pixels or instruments.',files=[w['key']for g in a.values()for w in g[0]['test']],inputs={n:digest(D/n)for n in sorted(inputs)})
 save(f/'lock.json',q)
 h=digest(f/'lock.json')
 with (f/'lock.sha256').open('x')as o:print(h+'  lock.json',file=o)
 assert verify_test(D)[0]==h
 print('Forecast',h,len(q['inputs']),q['utc'])
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 elif not sys.argv[1:]:print('Precheck',len(collect()),history(D))
 else:raise ValueError(sys.argv)
