"""Create one joint forecast. No verification request."""
from family import *
from test_lock import LOCK,REMOTE,WHITELIST,verify_test,audit
from discovery import atomic,utc
from pathlib import Path
def seal():
 f=BASE/'forecast';assert not f.exists()and not (BASE/'tests').exists()and not(BASE/'unlock.json').exists()
 audit()
 assert H==LOCK and set(TRIALS)==set(WHITELIST)
 inputs=set('allocation.json allocation.sha256 PLAN.md release.json receipts.jsonl.gz PROTOCOL.md freeze.py discovery.py filtering.py pairs.c detect.py scan.py injections.py injection_plan.json controls.csv control_clocks.csv family.py reserve.py verify_score.py calibrate.py fixtures.json common.py common.json test_lock.py clock.py evidence.py evidence.csv.gz diagnose.py context.py limits.csv mk_inputs.csv calendar.csv stellar.csv flares.py flare_stress.py gaia_catalog.py variable.py nearby.py nearby.json gaia_lookup.json inspect_prior.py prior_live.py prior.py roster.csv roles.csv.gz alerts.csv published.csv local.json register.py'.split())
 cases={str(k):v for k,v in stars()};related=[f'{k}_{j}'for k,seq in TRIALS.items()for j in seq if j]
 for n in ['scan','verification_calibration','cal_scan','injected']:
  for path in (BASE/n).glob('*.json'):inputs.add(str(path.relative_to(BASE)))
 for k in [*TRIALS,8869922]:
  inputs.add(f'derived/{k}.json')
  if k==5868793:continue
  d=BASE/f'prior/{k}';v=load(d/'screen.json');assert v['html_ok']and all(v['status'].values())and not v['files']and not v['html_tags']and not v['json_tags']
  assert not any(v['nasa'].values())and not v['datacite']['n']and not v['zenodo']['n']
  inputs.add(f'prior/{k}/screen.json')
  for p in sorted(d.glob('*.meta.json')):
   raw=p.with_suffix('').with_suffix('');assert digest(raw)==load(p)['sha256'];inputs.add(str(p.relative_to(BASE)))
  for p in (BASE/'yang_liu').glob(f'{k}*'):inputs.add(str(p.relative_to(BASE)))
 for tag in related+['8869922_1']:
  for path in ['diag','activity']:inputs.add(f'{path}/{tag}.json')
  if tag!='8869922_1':
   for name in ['prediction.json','grid.csv.gz']:inputs.add(f'clock/{tag}/{name}')
 for p in (BASE/'gaia_catalog').glob('*.meta.json'):
  raw=p.with_suffix('').with_suffix('');assert digest(raw)==load(p)['sha256'];inputs.add(str(p.relative_to(BASE)))
 assert all(not t['found']for t in load(BASE/'nearby.json').values())
 assert len(load(BASE/'fixtures.json'))==5
 for x in load(BASE/'fixtures.json').values():
  assert x['1']['status']=='recovered for follow-up'and x['-1']['status']=='not recovered'
 for p in inputs:assert (BASE/p).is_file(),p
 f.mkdir();atomic(f/'family.json',(json.dumps(cases,indent=1,allow_nan=False)+'\n').encode());inputs.add('forecast/family.json')
 obj=dict(utc=utc(),allocation=H,discovery_commit=REMOTE,scope='Six Kepler quarter files, four science hypotheses at three stars plus one known positive, only on release after an independent remote seal',inputs={p:digest(BASE/p)for p in sorted(inputs)})
 atomic(f/'lock.json',(json.dumps(obj,indent=1)+'\n').encode());h=digest(f/'lock.json')
 atomic(f/'lock.sha256',(h+'  lock.json\n').encode());assert verify_test()[0]==h
 print(h,len(inputs),obj['utc'])
if __name__=='__main__':seal()
