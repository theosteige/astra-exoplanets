"""Seal one joint forecast from discovery files only. No verification requests."""
from family import *
from test_lock import LOCK,REMOTE,WHITELIST,verify_test,audit
from discovery import atomic,utc
from freeze import SEAL
from pathlib import Path
def seal():
 f=BASE/'forecast';assert not f.exists()and not (BASE/'tests').exists()and not(BASE/'unlock.json').exists()
 audit()
 assert H==LOCK and set(TRIALS)==set(WHITELIST)
 inputs=set(SEAL)|set('''allocation.json allocation.sha256 release.json receipts.jsonl.gz verify_inputs.py PROTOCOL.md
 family.py reserve.py verify_score.py calibrate.py fixtures.json common.py common.json test_lock.py clock.py
 evidence.py evidence.csv.gz diagnose.py robust.py robust.json veto.py veto.json inspect_prior.py prior_live.py prior_review.py prior_review.json community.json
 register.py positive.py positive.json'''.split())
 cases={str(k):v for k,v in stars()}
 for name,glob,count in [('scan','*.json',40),('verification_calibration','*.json',11),('cal_scan','*.json',7),('injected','*.json',18),('derived','*.json',40),('diag','*.json',9),('clock','*/*',18)]:
  ps=sorted((BASE/name).glob(glob))
  assert len(ps)==count,(name,len(ps),count)
  for p in ps:inputs.add(str(p.relative_to(BASE)))
 for d in sorted((BASE/'prior').glob('*/screen.json')):
  v=load(d);assert v['html_ok']and all(v['status'].values())
  k=int(v['KIC']);inputs.add(str(d.relative_to(BASE)))
  if k in TRIALS:
   assert not v['local']and not v['zenodo']['n']
   if k==9718066:
    assert len(v['files'])==28 and len(v['json_tags'])==48 and len(v['html_tags'])==48
    assert set(t['pl_name']for t in v['nasa']['confirmed'])=={'Kepler-378 b','Kepler-378 c'}
    assert v['datacite']['n']==1 and v['datacite']['items'][0][0]=='10.5281/zenodo.24133037'
   else:
    assert not v['files']and not v['html_tags']and not v['json_tags']
    assert not any(v['nasa'].values())and not v['datacite']['n']
  for p in sorted(d.parent.glob('*.meta.json')):
   raw=p.with_suffix('').with_suffix('');assert digest(raw)==load(p)['sha256'];inputs.add(str(p.relative_to(BASE)))
 assert len(load(BASE/'fixtures.json'))==6
 for x in load(BASE/'fixtures.json').values():
  assert x['1']['status']=='recovered for follow-up'and x['-1']['status']=='not recovered'
 for p in inputs:
  item=BASE/p
  assert item.is_file()and (b'/'+b'Users/') not in item.read_bytes(),p
 f.mkdir();atomic(f/'family.json',(json.dumps(cases,indent=1,allow_nan=False)+'\n').encode());inputs.add('forecast/family.json')
 obj=dict(utc=utc(),allocation=H,discovery_commit=REMOTE,scope='Sixteen Kepler long-cadence files, four science hypotheses at three stars and two known positive controls. Independent remote seal required before release.',inputs={p:digest(BASE/p)for p in sorted(inputs)})
 atomic(f/'lock.json',(json.dumps(obj,indent=1)+'\n').encode());h=digest(f/'lock.json')
 atomic(f/'lock.sha256',(h+'  lock.json\n').encode());assert verify_test()[0]==h
 print(h,len(inputs),obj['utc'])
if __name__=='__main__':seal()
