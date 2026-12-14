"""Offline, byte-verified Kepler reconstruction from the archived original D arrays."""
from pathlib import Path
import argparse,csv,gzip,hashlib,io,json,os,shutil,subprocess,sys,tempfile,time
from freeze import D,digest,load,read,verify
from test_lock import verify_test,history
def integrity():
 assert __debug__
 lock=verify(D);manifest=load(D/'manifest.json')
 assert manifest['allocation']==lock
 for n,sha in manifest['files'].items():
  p=D/n
  assert not Path(n).is_absolute()and '..'not in Path(n).parts
  assert p.resolve().is_relative_to(D.resolve())and not p.is_symlink()and digest(p)==sha,n
 end,stars,seen=history(D);release=load(D/'release.json')
 assert manifest['remote']==release['remote'] and release['sha256']==lock
 for k in stars:assert digest(D/f'derived/{k}.npz')==load(D/f'derived/{k}.json')['product']
 roles=read(D/'roles.csv.gz');hold=[v for v in roles if v['role']=='test']
 assert len(read(D/'recovery.csv'))==32 and len(read(D/'anchors.json'))==3
 assert len(read(D/'nulls.csv'))==8*len(load(D/'injection_plan.json')['swaps'])
 assert len(read(D/'evidence_reasons.csv.gz'))==len(read(D/'evidence.csv.gz'))
 assert {a['key']for a in read(D/'evidence_stress.csv')}=={u['key']for u in json.loads(gzip.decompress((D/'diagnostic.json.gz').read_bytes()))['results']}
 if manifest.get('forecast'):
  h,plan,controls=verify_test(D)
  assert manifest['forecast']==h and len(controls['control'])==3
  if manifest.get('scored'):
   assert load(D/'results/scores.json')['lock']==h==load(D/'unlock.json')['sha256']
 else:
  assert not manifest.get('scored')and not (D/'tests').exists()and not (D/'results').exists()
 print('Verified',len(manifest['files']),'files,',len(seen),'original D visits,',len(hold),'original science H roles.',flush=True)
 return manifest
def execute(d,*args):
 env=os.environ.copy()
 for n in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[n]='1'
 env.pop('PYTHONPATH',None)
 env['PYTHONDONTWRITEBYTECODE']='1'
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
 if not (d/'forecast/lock.json').exists():return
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
  assert shutil.disk_usage(os.environ.get('TMPDIR')or tempfile.gettempdir()).free>10.5*2**30
  with tempfile.TemporaryDirectory(prefix='kepler-drift-',dir=os.environ.get('TMPDIR'))as path:
   root=Path(path);stage(root,m);rebuild(root,args.mode)
 print('Offline',args.mode,'completed in',round(time.monotonic()-start,2),'seconds',flush=True)
if __name__=='__main__':main()
