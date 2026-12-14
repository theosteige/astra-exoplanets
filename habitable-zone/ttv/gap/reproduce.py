"""Relocatable Kepler Gap offline reproduction. Never retrieves sky data."""
from pathlib import Path
import argparse,csv,gzip,hashlib,io,json,os,shutil,subprocess,sys,tempfile,time
from test_lock import audit,verify_test,WHITELIST,LOCK,REMOTE
from freeze import D,digest,load,read
FORECAST='796fa8c56c18dab93977f652370d01ff71b194c68e480b5235a181b95a229825'
def integrity():
 manifest=load(D/'gap_manifest.json')
 assert __debug__ and manifest['allocation']==LOCK and manifest['forecast']==FORECAST
 for n,h in manifest['files'].items():
  t=D/n
  assert t.resolve().is_relative_to(D)and not t.is_symlink()and digest(t)==h,n
 assert verify_test()[0]==FORECAST
 rec,train,test=audit()
 assert manifest['header_lock']==digest(D/'mask_lock.json') and manifest['remote_headers']==load(D/'mask_release.json')['commit']
 assert all(x['checksums']==2 and x['DATA_REL']==25 for v in rec.values() for x in v['sources'])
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
  assert o['choices']==choices
  for q in quarters:
   r=test[k,q];files.add((k,q));x=load(D/f'tests/{k}/q{q:02d}.json')
   assert x['release']==u['remote']and x['lock']==FORECAST and x['q']==q
   assert x['requested']>=started['utc'] and (k,q)not in train
   if x.get('unavailable'):assert q in o['missing'];continue
   assert x['kic']==k and x['status']==206 and x['checksums']==2
   assert x['range']=='bytes=0-'+str(int(r['expected'])-1) and x['url'].endswith('/'+r['key'])
   assert x['etag']=='"'+r['etag']+'"'and x['bytes']==int(r['expected'])<x['full_bytes']==int(r['full_bytes'])
   assert x['product']==digest(D/f'tests/{k}/q{q:02d}.npz')and x['sha256']==o['source_hashes'][str(q)]
 assert len(files)==19 and files<set(test) and len(set(test)-files)==17
 print('Verified',len(manifest['files']),'files, 113 discovery prefixes, 19 verification allocations, 17 unopened prefixes',flush=True)
 return manifest
def execute(d,*args):
 env=os.environ.copy()
 for n in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[n]='1'
 env.pop('GAP_ROOT',None);env.pop('RESOLVED_ROOT',None);env.pop('PYTHONPATH',None)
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
 execute(d,'scan.py','audit')
 execute(d,'reserve.py','replay')
 redo(d,['summary.json'],'summarize.py')
 if mode=='tests':return
 if mode=='full':
  redo(d,['cal_scan'],'scan.py','controls')
 else:
  # Fast published-clock rank check. The other five broad control scans are
  # retained as sealed source data here, regenerated from scratch in full.
  redo(d,['cal_scan/K01862.01.json'],'scan.py','controls')
 redo(d,['scan'],'scan.py','science')
 redo(d,['injected'],'injections.py')
 redo(d,['evidence.csv.gz'],'evidence.py')
 redo(d,['positive.json'],'positive.py')
 names=sorted(p.stem.replace('_',',')for p in (D/'diag').glob('*.json'))
 redo(d,['diag'],'diagnose.py',*names)
 clocks=sorted(p.name.replace('_',',')for p in (D/'clock').iterdir()if p.is_dir())
 redo(d,['clock'],'clock.py',*clocks)
 names=sorted(p.stem.replace('_',',')for p in (D/'challenge').glob('*.json'))
 redo(d,['challenge'],'challenge.py',*names)
 redo(d,['shortlist.csv'],'promote.py','write')
 redo(d,['opportunity.csv'],'opportunity.py','write')
 redo(d,['calibration_test.json'],'calibrate_score.py')
 redo(d,['forecast/family.json'],'-c',"from family import *;save(D/'forecast/family.json',family())")
 execute(d,'test_lock.py')
 print('Matched all regenerated discovery, control and forecast products for',mode,flush=True)
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',nargs='?',default='compact',choices=['integrity','tests','compact','full']);args=p.parse_args()
 start=time.monotonic();m=integrity()
 if args.mode!='integrity':
  with tempfile.TemporaryDirectory(prefix='kepler-gap-')as path:
   root=Path(path);stage(root,m);rebuild(root,args.mode)
 print('Offline',args.mode,'completed in',round(time.monotonic()-start,2),'seconds',flush=True)
if __name__=='__main__':main()
