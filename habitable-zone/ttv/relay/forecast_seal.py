"""One-time local freeze of the complete audit before a separate remote verification."""
from test_lock import *
def selected():
 files=set(SEAL)|set("""allocation.json allocation.sha256 release.json recovery.jsonl.gz PROTOCOL.md diagnostic.py diagnostic.log diagnostic.json sparse.py sparse.json extra_guard.py extra_guard.json
 family_power.py family_power.log planning.csv planning.json.gz replication_design.py replication_design.log trial_index.json trial_draws.f64 trial_epochs.csv
 replication.py replica_sim.py replica_artificial.log replica_artificial.json.gz replica_rotated.log replica_rotated.json.gz
 replica_power.py replica_power.csv replica_power.log test_lock.py forecast_seal.py reserve.py
 external.csv external.log train.log search.log inject.log evidence.log checkpoint.log spacecraft.log reference.log injection_summary.log calendar_screen.log contrast.log efficiency.log
 calendar_screen.py calendar_screen.csv.gz evidence.csv.gz evidence_controls.json evidence_stress.csv evidence_detail.json.gz spacecraft.py spacecraft.csv spacecraft.json.gz
 reference.py reference.csv reference.json.gz injection_rows.csv discovery_grids.csv control_rows.csv efficiency.py efficiency.csv efficiency_by_fit.csv stress_review.csv
 usp_records.csv usp_detail.json.gz decisions.csv""".split())
 for name in ['derived','scan']+[f'null{j:02d}'for j in range(12)]+[s+str(n)for s in ['positive','negative']for n in [13,16,23]]:
  for p in (D/name).iterdir():
   assert p.suffix in {'.json','.npz'}
   files.add(str(p.relative_to(D)))
 for k,r in load(D/'prior_sources.json').items():
  folder=D/'prior'/k
  files.add(str((folder/'screen.json').relative_to(D)))
  for q,v in r['receipts'].items():
   assert digest(folder/q)==v['sha256']
   files.add(str((folder/(q+'.meta.json')).relative_to(D)))
   if q.endswith('.csv'):files.add(str((folder/q).relative_to(D)))
 for n in files:
  p=D/n;assert p.is_file()and not p.is_symlink()
  assert (b'/' + b'Users/')not in p.read_bytes(),n
 return sorted(files)
def seal():
 assert not any((D/p).exists()for p in ('tests','unlock.json','forecast'))
 names=selected();latest,a=forecast_audit(D)
 keys=[r['key']for q in a.values()for r in q]
 time=datetime.datetime.now(datetime.timezone.utc).isoformat();assert time>latest
 data=dict(utc=time,allocation=LOCK,remote_discovery=REMOTE,scope='Replication audit of 192 signed discovery-selected clocks, conditional on the full family and original failed gates. Only these 23 previously unused DR25 long-cadence files after separate independent remote verification and explicit release. No pixel products, other quarters, or instruments.',files=keys,bytes=sum(int(v['expected'])for s in a.values()for v in s),inputs={n:digest(D/n)for n in names})
 root=D/'forecast';root.mkdir(exist_ok=False);save(root/'lock.json',data)
 h=digest(root/'lock.json')
 with (root/'lock.sha256').open('x')as f:f.write(h+'  lock.json\n')
 assert verify_test(D)[0]==h
 print('SHA256',h,'UTC',time,'inputs',len(names),'size',sum((D/n).stat().st_size for n in names))
if __name__=='__main__':
 assert sys.argv[1:]==['seal'];seal()
