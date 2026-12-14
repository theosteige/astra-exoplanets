"""Build isolated snapshot without retrieval or modifications to sealed records."""
from reproduce import *
def selected(complete):
 files=set(load(D/'allocation.json')['sealed'])|set(load(D/'forecast/lock.json')['inputs'])
 files.update('allocation.json allocation.sha256 forecast/lock.json forecast/lock.sha256 requirements.txt reproduce.py assemble.py restore.py'.split())
 for f in (D/'derived').glob('*.npz'):files.add(str(f.relative_to(D)))
 for f in (D/'prior').glob('*/*.csv'):files.add(str(f.relative_to(D)))
 if complete:
  files.update(['README.md','unlock.json','outcomes.json','outcomes.py','outcomes.csv','release_test.log','outcomes.log'])
  for f in (D/'tests').rglob('*'):
   if f.is_file():files.add(str(f.relative_to(D)))
 for n in files:
  p=D/n
  assert p.is_file()and not p.is_symlink(),n
  if p.suffix in ('.csv','.json','.md','.py','.tsv','.log'):
   assert (b'/'+b'Users/')not in p.read_bytes(),n
 return {n:digest(D/n)for n in sorted(files)}
def assemble(dest):
 assert verify_test()[0]==FORECAST
 dest.mkdir(exist_ok=False)
 files=selected(True)
 for n in files:
  p=dest/n;p.parent.mkdir(parents=True,exist_ok=True)
  shutil.copyfile(D/n,p)
 obj=dict(allocation=LOCK,forecast=FORECAST,remote_discovery=REMOTE,remote_test=load(D/'unlock.json')['remote'],bytes=sum((dest/n).stat().st_size for n in files),files=files)
 save=dest/'resonance_manifest.json';save.write_text(json.dumps(obj,indent=1)+'\n')
 print('Verified snapshot',len(files),obj['bytes'],digest(save),flush=True)
if __name__=='__main__':
 if sys.argv[1:]==['plan']:
  files=selected(False);print(len(files),sum((D/n).stat().st_size for n in files))
 else:
  assert sys.argv[1:]==['build'];assemble(D/'portable')
