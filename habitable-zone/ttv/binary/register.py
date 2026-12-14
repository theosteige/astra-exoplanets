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
 inputs=set(SEAL)|set("""allocation.json allocation.sha256 release.json recovery.jsonl.gz
 reference.csv reference.json.gz spacecraft.csv spacecraft.json.gz calendar_screen.csv.gz
 injection_rows.csv discovery_grids.csv control_rows.csv evidence.csv.gz evidence_controls.json evidence_stress.csv evidence_detail.json.gz
 clock.py family.py verify_score.py test_score.py test_lock.py reserve.py register.py forecast_power.py forecast_power.json forecast_power.csv.gz
 predictive.py noise560.json noise560.log calibrate.py calibration.json
 geometry_check.py discovery_geometry.csv geometry.log phase560.py phase560.log phase560.csv phase560.json refit560.py refit560.csv refit560_rolls.csv refit560.log
 dynamics560.py dynamics560.log dynamics560.csv dynamics560_check.csv dynamics560_rejected.csv dynamics560.json
 eccentric560.py eccentric560.csv eccentric560_rejected.csv eccentric560.log
 near_archive.json neighbor_flags.json neighbors.py near_test.py external.csv
 efficiency.csv efficiency_by_fit.csv rejected.csv anchor_test.csv
 allow.json PLAN.md PROTOCOL.md train.log search.log evidence.log checkpoint.log reference.log spacecraft.log inject.log injection_summary.log calendar_screen.log
 clock.log family.log calibration.log forecast_power.log anchor_test.log efficiency.log external.log""".split())
 for name,count in [('scan',10),('derived',10),('clock',2)]+[(prefix+size,6)for prefix in ('positive','negative')for size in ('13','16','23')]:
  parts=sorted((root/name).glob('*.json'));assert len(parts)==count
  inputs.update(str(p.relative_to(root))for p in parts)
 for k,w in load(root/'prior_sources.json').items():
  folder=root/'prior'/k
  inputs.add(str((folder/'screen.json').relative_to(root)))
  for name,meta in w['receipts'].items():
   assert digest(folder/name)==meta['sha256']
   inputs.add(str((folder/(name+'.meta.json')).relative_to(root)))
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
