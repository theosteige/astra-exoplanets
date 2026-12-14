"""Relocatable Kepler additional transit offline reproduction. Never retrieves sky data."""
from pathlib import Path
import argparse,csv,gzip,hashlib,io,json,os,shutil,subprocess,sys,tempfile,time
from test_lock import history,verify_test,WHITELIST,LOCK,REMOTE
from freeze import D,digest,load,read
FORECAST='59b593fc15eb02ccc71ab30a82950c44b7f581de5498e320d5bffaef59d1c0b2'
def audit():
 history(D)
 with gzip.open(D/'recovery.jsonl.gz','rt')as f:rec={v['KIC']:v for v in map(json.loads,f)}
 roles=read(D/'roles.csv.gz')
 table=lambda tag:{(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']==tag}
 return rec,table('train'),table('test')
def integrity():
 manifest=load(D/'interior_manifest.json')
 assert __debug__ and manifest['allocation']==LOCK and manifest['forecast']==FORECAST
 for n,h in manifest['files'].items():
  t=D/n
  assert t.resolve().is_relative_to(D)and not t.is_symlink()and digest(t)==h,n
 assert verify_test()[0]==FORECAST
 rec,train,test=audit()
 assert all(x['checksums']==3 and x['DATA_REL']==25 for v in rec.values() for x in v['sources'])
 assert all(r==load(D/f'derived/{k}.json') and r['product']==digest(D/f'derived/{k}.npz') for k,r in rec.items())
 for p in (D/'prior').glob('*/*.csv.meta.json'):
  assert digest(p.with_suffix('').with_suffix(''))==load(p)['sha256']
 u=load(D/'unlock.json');started=load(D/'tests/started.json');out=load(D/'tests/results.json')
 assert out['lock']==started['lock']==u['sha256']==FORECAST
 assert started['release']==out['release']==u['remote']==manifest['remote_test']
 assert started['utc']>started['remote_utc']==u['confirmed_utc']>load(D/'forecast/lock.json')['utc']
 files=set()
 for k,(choices,quarters) in WHITELIST.items():
  o=out['outcomes'][str(k)]
  assert o['choices']==choices and not o['missing']
  for q in quarters:
   x=load(D/f'tests/{k}/q{q:02d}.json')
   assert x['release']==u['remote']and x['lock']==FORECAST and x['q']==q and x['kic']==k
   assert x['checksums']==3 and x['etag']==test[k,q]['etag'] and x['requested']>=started['utc'] and x['received']>=x['requested']
   assert x['sha256']==o['source_hashes'][str(q)]and x['product']==digest(D/f'tests/{k}/q{q:02d}.npz')
   assert x['expected_bytes']==int(test[k,q]['expected'])and (k,q)not in train
   files.add((k,q))
 actual={(int(p.parent.name),int(p.stem[1:]))for p in (D/'tests').glob('*/*.npz')}
 assert actual==files and len(files)==len(load(D/'forecast/lock.json')['files'])and len(set(test)-files)==180-len(files)
 assert set(train).isdisjoint(test) and len(train)==572 and len(test)==180
 print('Verified',len(manifest['files']),'package files, 572 spent discovery visits,',len(files),'released test visits,',len(test)-len(files),'unaccessed assignments',flush=True)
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
 if args[0] in ['reserve.py','scan.py'] and args[1] in ['audit','replay']:print(sub.stdout.rstrip(),flush=True)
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
  if a.suffix=='.gz':assert gzip.decompress(a.read_bytes())==gzip.decompress(b.read_bytes()),n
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
 redo(d,['opportunity.csv'],'opportunity.py')
 if mode=='full':
  redo(d,['scan'],'scan.py','search')
  redo(d,['calendar_screen.csv.gz'],'calendar_screen.py','publish')
  redo(d,['positive','negative'],'scan.py','inject')
  redo(d,['evidence.csv.gz','evidence_controls.json'],'evidence.py')
  redo(d,['evidence_stress.csv','evidence_detail.json.gz'],'checkpoint.py')
  redo(d,['spacecraft.csv','spacecraft.json.gz'],'spacecraft.py')
  redo(d,['reference.csv','reference.json.gz'],'reference.py')
  redo(d,['follow.json'],'follow.py')
  redo(d,['injection_rows.csv','discovery_grids.csv','control_rows.csv'],'injection_summary.py')
  redo(d,['activity_guard.csv','activity_guard.json.gz'],'activity_guard.py')
  redo(d,['discontinuities.csv','discontinuities.json.gz'],'discontinuities.py')
  redo(d,['clock'],'clock.py')
  redo(d,['sensitivity.json'],'sensitivity.py')
  redo(d,['support.json'],'support.py')
  redo(d,['calibration.json'],'calibrate.py')
  execute(d,'test_lock.py')
 execute(d,'reserve.py','replay')
 redo(d,['outcomes.json','outcomes.csv'],'outcomes.py')
 execute(d,'test_lock.py')
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',nargs='?',default='full',choices=['integrity','tests','full']);args=p.parse_args()
 start=time.monotonic();m=integrity()
 if args.mode!='integrity':
  with tempfile.TemporaryDirectory(prefix='kepler-interior-')as path:
   root=Path(path);stage(root,m);rebuild(root,args.mode)
 print('Offline',args.mode,'completed in',round(time.monotonic()-start,2),'seconds',flush=True)
if __name__=='__main__':main()
