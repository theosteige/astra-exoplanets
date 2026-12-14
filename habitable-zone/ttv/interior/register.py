"""Freeze exact prospective files, test rules, integrated clocks and previous selection audit."""
from test_lock import *
from freeze import save
import datetime,sys
def make_allow():
 assert not (D/'allow.json').exists()and not (D/'forecast').exists()and not (D/'tests').exists()
 history(D);a=calculate(D)
 out={k:dict(choices=[r['choice']for r in v],quarters=sorted(int(s['quarter'])for s in v[0]['test']))for k,v in a.items()}
 save(D/'allow.json',out)
 print('Proposed only',len(out),sum(len(t['quarters'])for t in out.values()),sum(len(t['choices'])for t in out.values()))
def collect(root=D):
 assert not (root/'tests').exists()and not (root/'unlock.json').exists()
 inputs=set(SEAL)|set("""allocation.json allocation.sha256 release.json recovery.jsonl.gz verify_inputs.py
 reference.py reference.csv reference.json.gz spacecraft.py spacecraft.csv spacecraft.json.gz opportunity.py opportunity.csv activity_guard.py activity_guard.log activity_guard.csv activity_guard.json.gz
 discontinuities.py discontinuities.log discontinuities.csv discontinuities.json.gz proposed_names.json literature.md
 calendar_screen.py calendar_screen.csv.gz follow.py follow.json
 injection_summary.py injection_rows.csv discovery_grids.csv control_rows.csv
 evidence.csv.gz evidence_controls.json evidence_stress.csv evidence_detail.json.gz
 prior_tag_review.py record_review.py prior_review.json
 clock.py family.py verify_score.py test_score.py test_lock.py reserve.py register.py sensitivity.py sensitivity.json support.py support.json calibrate.py calibration.json
 allow.json public_assert.log PLAN.md PROTOCOL.md validated.log search.log evidence.log stress.log follow.log reference.log spacecraft.log inject.log injection_summary.log calendar_screen.log clock.log family.log calibration.log sensitivity.log support.log opportunity.log""".split())
 for name,count in [('scan',45),('derived',45),('positive',12),('negative',12),('clock',sum(len(v[0])for v in WHITELIST.values()))]:
  parts=sorted((root/name).glob('*.json'));assert len(parts)==count
  inputs.update(str(p.relative_to(root))for p in parts)
 for p in sorted((root/'prior').glob('*/screen.json')):
  inputs.add(str(p.relative_to(root)))
  for v,ok in load(p)['status'].items():
   if not ok:continue
   path=p.parent/(v+'.meta.json');assert digest(p.parent/v)==load(path)['sha256']
   inputs.add(str(path.relative_to(root)))
 for n in inputs:assert (root/n).is_file()and (b'/'+b'Users/')not in (root/n).read_bytes(),n
 return inputs
def seal():
 assert not (D/'forecast').exists()
 inputs=collect();forecast_audit(D);a=calculate(D)
 f=D/'forecast';f.mkdir();save(f/'family.json',a)
 inputs.add('forecast/family.json')
 targets=[w for g in a.values()for w in g[0]['test']]
 q=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),allocation=LOCK,discovery_commit=REMOTE,scope='Only the exact DR25 long-cadence files below after separate independent verification. No other visits, pixels or instruments.',files=[w['key']for w in targets],bytes=sum(int(w['expected'])for w in targets),inputs={n:digest(D/n)for n in sorted(inputs)})
 save(f/'lock.json',q)
 h=digest(f/'lock.json')
 with (f/'lock.sha256').open('x')as o:print(h+'  lock.json',file=o)
 assert verify_test(D)[0]==h
 print('Forecast',h,len(q['inputs']),q['utc'])
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 elif sys.argv[1:]==['allow']:make_allow()
 elif not sys.argv[1:]:print('Precheck',len(collect()),forecast_audit(D))
 else:raise ValueError(sys.argv)
