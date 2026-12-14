"""Create a clean portable package from verified local records. No new acquisition."""
from reproduce import *
from test_lock import verify_test
def selected():
 h,allowed=verify_test(D);assert h==REPLICATION
 files=set(load(D/'forecast/lock.json')['inputs'])|set('forecast/lock.json forecast/lock.sha256 assemble.py reproduce.py restore.py README.md'.split())
 opened=(D/'tests/results.json').exists()
 if opened:
  files.update('unlock.json tests/started.json tests/results.json replication.log summary_scores.py outcomes.csv outcomes.log'.split())
  for k,rr in allowed.items():
   for v in rr:
    p=f"tests/{k}/q{int(v['quarter']):02}"
    files.add(p+'.json')
    if not load(D/(p+'.json')).get('unavailable'):files.add(p+'.npz')
 else:assert not (D/'tests').exists()and not (D/'unlock.json').exists()
 for name in files:
  p=D/name;assert p.is_file()and not p.is_symlink()and (b'/'+b'Users/')not in p.read_bytes(),name
 return sorted(files),opened
def assemble():
 assert verify()==LOCK and shutil.disk_usage(D).free>12.*2**30
 names,opened=selected();dest=D/'portable'
 out=dict(allocation=LOCK,remote=REMOTE,replication=REPLICATION,opened=opened,test_remote=load(D/'unlock.json')['remote']if opened else None,total_bytes=sum((D/n).stat().st_size for n in names),files={n:digest(D/n)for n in names})
 dest.mkdir(exist_ok=False)
 for n in names:
  target=dest/n;target.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(D/n,target)
  assert digest(target)==out['files'][n]
 file=dest/'remnant_manifest.json';file.write_text(json.dumps(out,indent=1)+'\n')
 print('Portable',len(names),out['total_bytes'],digest(file),flush=True)
if __name__=='__main__':assemble()
