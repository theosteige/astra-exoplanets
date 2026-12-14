"""Relocatable Kepler limited-calendar offline reproduction. Never retrieves sky data."""
from pathlib import Path
import argparse,csv,gzip,hashlib,io,json,os,shutil,subprocess,sys,tempfile,time
from test_lock import audit,verify_test,WHITELIST,LOCK,REMOTE
from freeze import D,digest,load,read
FORECAST='f838e99779a2062ae8ba6b0e3416852f64c865fea45d26d4edd1350dc544d250'
def integrity():
 manifest=load(D/'elongated_manifest.json')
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
 assert actual==files and len(files)==44 and len(set(test)-files)==337
 print('Verified',len(manifest['files']),'package files, 517 discovery visits, 44 released test visits, 337 unaccessed assignments',flush=True)
 return manifest
def execute(d,*args):
 env=os.environ.copy()
 for n in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[n]='1'
 env.pop('PYTHONPATH',None);env['ELONGATED_ROOT']=str(d);env['RESOLVED_ROOT']=str(d)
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
 execute(d,'reserve.py','replay')
 redo(d,['summary.json'],'summarize.py')
 execute(d,'report_table.py')
 if mode=='tests':return
 redo(d,['inner.json'],'inner_density.py','write')
 redo(d,['stellar_audit.json'],'stellar_audit.py','write')
 redo(d,['cal_scan'],'scan.py','controls')
 if mode=='full':
  redo(d,['scan'],'scan.py','science')
  redo(d,['injected'],'injections.py')
  redo(d,['first.csv.gz'],'-c',"from evidence import *;allrows(BASE,'first.csv.gz',34)")
  redo(d,['evidence.csv.gz'],'evidence.py')
  redo(d,['shortlist.json'],'promote.py','write')
  redo(d,['challenge.csv','challenge.json.gz'],'challenge.py')
  redo(d,['diag'],'explored.py','diag')
 else:
  ix={int(x['KIC']):x['index']for x in read(D/'roster.csv')}
  for k,(choices,qs)in WHITELIST.items():
   if choices!=[0]:redo(d,[f'scan/{k}.json'],'scan.py','science',ix[k],ix[k])
  execute(d,'promote.py')
 redo(d,['positive.json'],'positive.py')
 redo(d,['clock'],'explored.py','clock')
 redo(d,['forecast/family.json'],'-c',"from family import *;save(D/'forecast/family.json',family())")
 if mode=='full':redo(d,['calibration_test.json'],'calibrate_score.py')
 execute(d,'test_lock.py')
 print('Matched all regenerated discovery, control and forecast products for',mode,flush=True)
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',nargs='?',default='full',choices=['integrity','tests','compact','full']);args=p.parse_args()
 start=time.monotonic();m=integrity()
 if args.mode!='integrity':
  with tempfile.TemporaryDirectory(prefix='kepler-elongated-')as path:
   root=Path(path);stage(root,m);rebuild(root,args.mode)
 print('Offline',args.mode,'completed in',round(time.monotonic()-start,2),'seconds',flush=True)
if __name__=='__main__':main()
