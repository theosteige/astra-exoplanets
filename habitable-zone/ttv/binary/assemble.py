"""Create a clean portable split verification bundle from a working copy. Never request external data."""
from reproduce import *
def selected():
 files=set(SEAL)|set("""allocation.json allocation.sha256 release.json recovery.jsonl.gz reproduce.py restore.py assemble.py README.md
 external.csv external.log train.log search.log inject.log evidence.log checkpoint.log spacecraft.log reference.log injection_summary.log calendar_screen.log anchor_test.log efficiency.log
 calendar_screen.py calendar_screen.csv.gz evidence.csv.gz evidence_controls.json evidence_stress.csv evidence_detail.json.gz spacecraft.py spacecraft.csv spacecraft.json.gz
 reference.py reference.csv reference.json.gz injection_rows.csv discovery_grids.csv control_rows.csv anchor_test.py anchor_test.csv efficiency.py efficiency.csv efficiency_by_fit.csv rejected.csv
 neighbors.py near_test.py near_archive.json neighbor_flags.json
 geometry_check.py discovery_geometry.csv geometry.log phase560.py phase560.log phase560.csv phase560.json refit560.py refit560.csv refit560_rolls.csv refit560.log
 dynamics560.py dynamics560.log dynamics560.csv dynamics560_check.csv dynamics560_rejected.csv dynamics560.json dynamics_verify.py
""".split())
 files.update(load(D/'forecast/lock.json')['inputs'])
 files.update(['forecast/lock.json','forecast/lock.sha256','unlock.json','tests/started.json','tests/results.json','test.log'])
 files.update(str(p.relative_to(D))for p in (D/'tests/8845205').glob('q*')if p.suffix in ('.npz','.json'))
 for name in ['derived','scan']+[s+str(n)for s in ['positive','negative']for n in [13,16,23]]:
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
def assemble():
 from test_lock import verify_test
 assert verify_test(D)[0]==TEST==load(D/'unlock.json')['sha256']
 assert verify()==LOCK and shutil.disk_usage(D).free>=12.03*2**30
 names=selected();dest=D/'portable'
 out=dict(allocation=LOCK,remote=REMOTE,test=TEST,test_remote=load(D/'unlock.json')['remote'],total_bytes=sum((D/n).stat().st_size for n in names),files={n:digest(D/n)for n in names})
 dest.mkdir(exist_ok=False)
 for n in names:
  target=dest/n;target.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(D/n,target)
  assert digest(target)==out['files'][n]
 file=dest/'binary_manifest.json';file.write_text(json.dumps(out,indent=1)+'\n')
 print('Portable',len(names),out['total_bytes'],digest(file),flush=True)
if __name__=='__main__':assemble()
