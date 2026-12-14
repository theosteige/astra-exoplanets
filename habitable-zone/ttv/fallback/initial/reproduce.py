"""Offline, byte-verified Kepler reconstruction from the archived original D arrays."""
from pathlib import Path
import argparse,csv,gzip,hashlib,io,json,os,shutil,subprocess,sys,tempfile,time
from freeze import D,digest,load,read,verify,SEAL
from test_lock import verify_test
LOCK='48749e102b3a08f85a6483d3c923ac30b3feb949419f0da67b668f5731dbd841'
def integrity():
 assert __debug__ and verify(D)==LOCK
 manifest=load(D/'fallback_manifest.json')
 assert manifest['allocation']==LOCK
 h,plan,controls=verify_test(D)
 assert h==manifest['forecast']
 assert len(plan['science_files'])==42 and len(controls['control'])==4
 for n,sha in manifest['files'].items():
  p=D/n
  assert p.resolve().is_relative_to(D.resolve())and not p.is_symlink()and digest(p)==sha,n
 tables=read(D/'roles.csv.gz')
 def role(tag):return {(int(v['KIC']),int(v['quarter'])):v for v in tables if v['role']==tag}
 train,hold=role('train'),role('test')
 release=load(D/'release.json');assert release['remote']==manifest['remote']and release['sha256']==LOCK and release['role']=='train'
 assert release['confirmed_utc']>load(D/'allocation.json')['utc']
 seen=set()
 with gzip.open(D/'recovery.jsonl.gz','rt')as f:rec={int(q['KIC']):q for q in map(json.loads,f)}
 with gzip.open(D/'ledger.json.gz','rt')as f:original=json.load(f)
 for k,r in rec.items():
  assert r['allocation']==LOCK and r['release']==release['remote']
  assert r['starts']>release['confirmed_utc']and r['ends']>=r['starts']
  assert r==load(D/f'derived/{k}.json')
  assert r['product']==digest(D/f'derived/{k}.npz')==original[str(k)]['npz']
  assert len(r['retrieved'])==(0 if r['mode']=='local'else len(r['sources']))
  for i,x in enumerate(r['sources']):
   key=k,x['q'];assert key not in seen and x['KEPLERID']==k and x['q']==x['QUARTER']
   assert x['sha256']==train[key]['seen_sha'] and x['checksums']>=2
   if r['mode']=='public':
    u=r['retrieved'][i]
    assert u['sha256']==x['sha256'] and u['requested']>=r['starts']
    assert u['etag']==train[key]['etag'] and u['checksums']>=2
   seen.add(key)
  s=load(D/f'scan/{k}.json');assert s['allocation']==LOCK and s['arrays']==r['array_sha256']
 assert len(rec)==34 and len(hold)==111 and set(train)==seen and set(hold).isdisjoint(seen)
 assert len(read(D/'recovery.csv'))==32 and len(read(D/'nulls.csv'))==48 and len(load(D/'anchors.json'))==5
 assert len(read(D/'evidence_reasons.csv.gz'))==len(read(D/'evidence.csv.gz'))
 assert {a['key']for a in read(D/'evidence_stress.csv')}=={u['key']for u in json.loads(gzip.decompress((D/'diagnostic.json.gz').read_bytes()))['results']}
 if manifest.get('scored'):
  assert load(D/'results/scores.json')['lock']==h
 print('Verified',len(manifest['files']),'files,',len(seen),'original discovery quarters,',len(hold),'reserved in first allocation.',flush=True)
 return manifest
def execute(d,*args):
 env=os.environ.copy()
 for n in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[n]='1'
 env.pop('PYTHONPATH',None)
 now=time.monotonic()
 print('Running',args[0], ' '.join(args[1:3])[:48],flush=True)
 sub=subprocess.run([sys.executable,'-B',*args],cwd=d,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
 if sub.returncode:
  print(sub.stdout,flush=True)
  raise RuntimeError(' '.join(args))
 if args[0] in ['reserve.py','scan.py'] and args[1] in ['audit','repeat','replay']:print(sub.stdout.rstrip(),flush=True)
 print('Passed in',round(time.monotonic()-now,2),'seconds',flush=True)
def stage(d,m):
 for n in m['files']:
  p=d/n;p.parent.mkdir(exist_ok=True,parents=True)
  shutil.copyfile(D/n,p)
def equate(d,n):
 a,b=D/n,d/n
 if a.is_dir():
  paths=sorted(str(p.relative_to(D))for p in a.rglob('*')if p.is_file())
  assert sorted(str(p.relative_to(d))for p in b.rglob('*')if p.is_file())==paths,n
  for member in paths:equate(d,member)
 else:
  if a.suffix=='.gz':
   assert gzip.decompress(a.read_bytes())==gzip.decompress(b.read_bytes()),n
   # Preserve the original gzip container for subsequent signed-byte checks.
   if digest(a)!=digest(b):shutil.copyfile(a,b)
  elif a.suffix=='.npz' and digest(a)!=digest(b):
   import numpy as np
   with np.load(a,allow_pickle=False)as x,np.load(b,allow_pickle=False)as y:
    assert sorted(x.files)==sorted(y.files)and all(x[v].dtype==y[v].dtype and np.array_equal(x[v],y[v])for v in x.files),n
   shutil.copyfile(a,b)
  else:assert digest(a)==digest(b),n
def redo(d,items,*args):
 # The root is always a temporary copy. Force production from first principles.
 for n in items:
  p=d/n
  if p.is_dir():shutil.rmtree(p)
  else:p.unlink()
 execute(d,*args)
 for n in items:equate(d,n)

def rebuild(d,mode):
 execute(d,'verify_inputs.py')
 if mode=='full':
  redo(d,['scan'],'scan.py','search')
  redo(d,['positive','negative'],'scan.py','inject')
  redo(d,['swap'],'scan.py','swap')
 redo(d,['evidence.csv.gz','evidence_controls.json'],'evidence.py')
 redo(d,['evidence_stress.csv','evidence_detail.json.gz','evidence_reasons.csv.gz'],'checkpoint.py')
 redo(d,['diagnostic.json.gz'],'diagnostic.py')
 redo(d,['recovery.csv','nulls.csv','anchors.json'],'recovery.py')
 redo(d,['local_clocks.json','shift_forecasts.npz'],'phase_uncertainty.py')
 redo(d,['adaptive.json','adaptive_draws.f64'],'adaptive.py')
 redo(d,['forecast/predictions.json','forecast/draws.f64'],'registration.py')
 if mode=='full':
  redo(d,['forecast/rehearsal.json.gz','forecast/rehearsal_summary.json'],'rehearsal.py')
  redo(d,['forecast/separated.json.gz','forecast/separated_summary.json'],'split_rehearsal.py')
 execute(d,'test_lock.py')
 if (d/'results/scores.json').is_file():execute(d,'reserve.py','repeat')
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',nargs='?',default='full',choices=['integrity','test','diagnostics','full']);args=p.parse_args()
 start=time.monotonic();m=integrity()
 if args.mode=='test':
  assert m['scored']
  execute(D,'reserve.py','repeat')
 elif args.mode!='integrity':
  with tempfile.TemporaryDirectory(prefix='kepler-drift-',dir=os.environ.get('TMPDIR'))as path:
   root=Path(path);stage(root,m);rebuild(root,args.mode)
 print('Offline',args.mode,'completed in',round(time.monotonic()-start,2),'seconds',flush=True)
if __name__=='__main__':main()
