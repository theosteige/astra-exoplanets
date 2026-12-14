"""Create a clean portable discovery-only bundle from a working copy. Never request external data."""
from reproduce import *
def selected():
 files=set(SEAL)|set("""allocation.json allocation.sha256 release.json recovery.jsonl.gz reproduce.py restore.py assemble.py README.md
 external.csv external.log train.log search.log inject.log evidence.log checkpoint.log spacecraft.log reference.log injection_summary.log calendar_screen.log anchor_test.log efficiency.log
 calendar_screen.py calendar_screen.csv.gz evidence.csv.gz evidence_controls.json evidence_stress.csv evidence_detail.json.gz spacecraft.py spacecraft.csv spacecraft.json.gz
 reference.py reference.csv reference.json.gz injection_rows.csv discovery_grids.csv control_rows.csv anchor_test.py anchor_test.csv efficiency.py efficiency.csv efficiency_by_fit.csv rejected.csv
 timing_check.py timing_check.json phase_check.py phase_check.csv phase_check.log
 synthetic_orbits.py synthetic_orbits.csv synthetic_checks.csv synthetic_report.json synthetic.log synthetic_verify.py""".split())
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
 assert not any((D/p).exists()for p in ('tests','unlock.json','forecast'))
 assert verify()==LOCK and shutil.disk_usage(D).free>=12.29*2**30
 names=selected();dest=D/'portable'
 out=dict(allocation=LOCK,remote=REMOTE,total_bytes=sum((D/n).stat().st_size for n in names),files={n:digest(D/n)for n in names})
 dest.mkdir(exist_ok=False)
 for n in names:
  target=dest/n;target.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(D/n,target)
  assert digest(target)==out['files'][n]
 file=dest/'wide_manifest.json';file.write_text(json.dumps(out,indent=1)+'\n')
 print('Portable',len(names),out['total_bytes'],digest(file),flush=True)
if __name__=='__main__':assemble()
