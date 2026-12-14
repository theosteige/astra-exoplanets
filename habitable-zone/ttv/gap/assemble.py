"""Build isolated snapshot without retrieval or modifications to sealed records."""
from reproduce import *
def selected(complete):
 files=set(load(D/'allocation.json')['sealed'])|set(load(D/'forecast/lock.json')['inputs'])
 files.update('allocation.json allocation.sha256 forecast/lock.json forecast/lock.sha256 requirements.txt reproduce.py assemble.py'.split())
 for name in 'derived scan cal_scan diag clock challenge injected'.split():
  for f in (D/name).rglob('*'):
   if f.is_file()and f.suffix in ['.csv','.tsv','.json','.gz','.npz']:files.add(str(f.relative_to(D)))
 for f in (D/'prior').glob('*/*'):
  if f.is_file() and (f.name.endswith('meta.json')or f.name=='screen.json'or f.suffix=='.csv'):files.add(str(f.relative_to(D)))
 if complete:
  files.update(['README.md','REPLAY.md','check_sources.py','unlock.json','summary.json','summarize.py'])
  for f in (D/'tests').rglob('*'):
   if f.is_file():files.add(str(f.relative_to(D)))
 for n in files:
  p=D/n
  assert p.is_file()and not p.is_symlink(),n
  if p.suffix in ('.csv','.json','.md','.py','.tsv'):
   assert (b'/'+b'Users/')not in p.read_bytes(),n
 return {n:digest(D/n)for n in sorted(files)}
def assemble(dest):
 assert verify_test()[0]==FORECAST
 dest.mkdir(exist_ok=False)
 files=selected(True)
 for n in files:
  p=dest/n;p.parent.mkdir(parents=True,exist_ok=True)
  shutil.copyfile(D/n,p)
 obj=dict(allocation=LOCK,forecast=FORECAST,header_lock=digest(D/"mask_lock.json"),remote_headers=load(D/"mask_release.json")["commit"],remote_discovery=REMOTE,remote_test=load(D/'unlock.json')['remote'],bytes=sum((dest/n).stat().st_size for n in files),files=files)
 save=dest/'gap_manifest.json';save.write_text(json.dumps(obj,indent=1)+'\n')
 print('Verified snapshot',len(files),obj['bytes'],digest(save),flush=True)
if __name__=='__main__':
 if sys.argv[1:]==['plan']:
  files=selected(False);print(len(files),sum((D/n).stat().st_size for n in files))
 else:
  assert sys.argv[1:]==['build'];assemble(D/'portable')
