"""Relocatable Kepler additional transit offline reproduction. Never retrieves sky data."""
from pathlib import Path
import argparse,csv,gzip,hashlib,io,json,os,shutil,subprocess,sys,tempfile,time
from freeze import D,digest,load,read,verify,SEAL
LOCK='bb399e8305b0f2be97e9e94c4175da53ec307d15f88fdbb631fab977bbf4b49d'
REMOTE='42cdc8cb2f25c9346594c107a6becaa888ac5583'
REPLICATION='c42a743b2c08d1b2baa06e5a189f124bb8dc56303a4aad2d0afe8514b709c79f'
def audit():
 with gzip.open(D/'recovery.jsonl.gz','rt')as f:rec={v['KIC']:v for v in map(json.loads,f)}
 roles=read(D/'roles.csv.gz')
 table=lambda tag:{(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']==tag}
 return rec,table('train'),table('test')
def integrity():
 manifest=load(D/'relay_manifest.json')
 assert __debug__ and manifest['allocation']==LOCK and manifest['remote']==REMOTE
 for n,h in manifest['files'].items():
  t=D/n
  assert t.resolve().is_relative_to(D)and not t.is_symlink()and digest(t)==h,n
 assert verify()==LOCK and set(SEAL)<=set(manifest['files'])
 rec,train,test=audit()
 assert all(x['checksums']==3 and x['DATA_REL']==25 for v in rec.values() for x in v['sources'])
 assert all(r==load(D/f'derived/{k}.json') and r['product']==digest(D/f'derived/{k}.npz') for k,r in rec.items())
 for p in (D/'prior').glob('*/*.csv.meta.json'):
  assert digest(p.with_suffix('').with_suffix(''))==load(p)['sha256']
 assert len(rec)==10 and len(train)==120 and len(test)==23 and set(test).isdisjoint(train)
 from test_lock import verify_test
 h,allowed=verify_test(D)
 assert h==REPLICATION==manifest['replication'] and set(load(D/'forecast/lock.json')['inputs'])<=set(manifest['files'])
 assert {(k,int(x['quarter']))for k,tab in allowed.items()for x in tab}==set(test)
 if manifest['opened']:
  auth=load(D/'unlock.json');start=load(D/'tests/started.json')
  assert auth['role']=='replication' and auth['sha256']==h and auth['remote']==start['release']==manifest['test_remote']
  assert auth['files']==load(D/'forecast/lock.json')['files']
  assert start['utc']>auth['confirmed_utc']>load(D/'forecast/lock.json')['utc']
  for k,a in allowed.items():
   for row in a:
    m=D/'tests'/str(k)/('q%02d.json'%int(row['quarter']))
    t=load(m);assert t['lock']==h and t['q']==int(row['quarter'])and t['release']==auth['remote'] and t['requested']>=start['utc']
    if not t.get('unavailable'):
     assert t['checksums']==3 and t['etag']==row['etag']and t['expected_bytes']==int(row['expected']) and t['kic']==k
     assert digest(m.with_suffix('.npz'))==t['product']
  scored=load(D/'tests/results.json');assert scored['lock']==h and scored['release']==auth['remote']
  result=scored['replication'];assert result['phases']==131071 and len(result['science'])==192 and len(result['controls'])==6
 else:assert not (D/'tests').exists()and not (D/'unlock.json').exists()
 x=load(D/'release.json');assert x['role']=='train'and x['remote']==REMOTE and x['sha256']==LOCK
 assert x['confirmed_utc']>load(D/'allocation.json')['utc']
 seen=set();count=0
 for k,v in rec.items():
  assert v['mode']in ('public','local')and v['starts']>x['confirmed_utc']and v['release']==REMOTE and v['allocation']==LOCK
  if v['mode']=='public':assert len(v['sources'])==len(v['retrieved'])
  else:assert not v['retrieved']
  products=load(D/'control_origin.json')['products']
  if str(k)in products:assert v['product']==products[str(k)]
  for idx,src in enumerate(v['sources']):
   q=src['q'];assert src['KEPLERID']==k and q==src['QUARTER']
   extra=train[k,q]
   assert src['sha256']==extra['seen_sha']
   if v['mode']=='public':
    w=v['retrieved'][idx]
    assert w['q']==q and w['sha256']==src['sha256']and w['etag']==extra['etag']
    assert v['starts']<=w['requested']<=w['received']<=v['ends']
    assert w['url'].endswith(extra['key'].split('/public/')[-1])
   seen.add((k,q));count+=src['valid']
 assert count==sum(a["valid"]for v in json.loads(gzip.decompress((D/"ledger.json.gz").read_bytes())).values()for a in v["records"])and seen==set(train)
 assert set(read(D/'efficiency.csv')[0])>={'recovered','passed'}
 for q in ('positive','negative'):
  for n in (13,16,23):
   folder=D/(q+str(n));assert len(list(folder.glob('*.json')))==6
   for name in folder.glob('*.json'):
    v=load(name);k=int(name.stem);assert v['arrays']==rec[k]['array_sha256'] and v['injection_sign']==(1 if q=='positive'else -1)
    assert v['truth']in load(D/'injection_plan.json')['plans']
 scores=read(D/'evidence_stress.csv')
 assert len(read(D/'efficiency.csv'))==36
 assert {x['key']for x in scores}=={x['key']for x in read(D/'external.csv')}
 assert len(read(D/'control_rows.csv'))==4
 assert {x['key']for x in scores}=={x['key']for x in read(D/'decisions.csv')}
 for i in range(12):
  n=load(D/f'null{i:02d}/5080636.json')
  assert n['null']==i and n['arrays']==rec[5080636]['array_sha256']and n['allocation']==LOCK
 record=json.loads(gzip.decompress((D/'usp_detail.json.gz').read_bytes()))
 assert len(record)==19 and all(len(t['uncertainty'])==16 for u in record for t in u['tests'].values())
 for k,w in load(D/'prior_sources.json').items():
  assert digest(D/'prior'/k/'screen.json')==w['screen']
  for v,meta in w['receipts'].items():
   assert load(D/'prior'/k/(v+'.meta.json'))==meta
 print('Verified',len(manifest['files']),'files and 120 prior discovery quarters. Registered test files',len(test),'released',manifest['opened'],flush=True)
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
  if a.suffix=='.gz':
   assert gzip.decompress(a.read_bytes())==gzip.decompress(b.read_bytes()),n
   # Preserve the original gzip container for subsequent signed-byte checks.
   if digest(a)!=digest(b):shutil.copyfile(a,b)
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
  redo(d,[prefix+size for prefix in ['positive','negative']for size in ['13','16','23']],'scan.py','inject')
 redo(d,['calendar_screen.csv.gz'],'calendar_screen.py','publish')
 redo(d,['evidence.csv.gz','evidence_controls.json'],'evidence.py')
 redo(d,['evidence_stress.csv','evidence_detail.json.gz'],'checkpoint.py')
 redo(d,['external.csv'],'external.py')
 redo(d,['spacecraft.csv','spacecraft.json.gz'],'spacecraft.py')
 redo(d,['reference.csv','reference.json.gz'],'reference.py')
 redo(d,['injection_rows.csv','discovery_grids.csv','control_rows.csv'],'injection_summary.py')
 redo(d,['efficiency.csv','efficiency_by_fit.csv','stress_review.csv'],'efficiency.py')
 regimes=['usp_records.csv','usp_detail.json.gz','decisions.csv']
 if mode=='full':regimes+=[f'null{j:02d}'for j in range(12)]
 redo(d,regimes,'contrast.py')
 redo(d,['sparse.json'],'sparse.py')
 redo(d,['diagnostic.json'],'diagnostic.py')
 if mode=='full':
  redo(d,['planning.json.gz','planning.csv'],'family_power.py')
  redo(d,['trial_draws.f64','trial_epochs.csv','trial_index.json'],'replication_design.py')
  for label in ('artificial','rotated'):
   redo(d,[f'replica_{label}.json.gz'],'replica_sim.py',label)
  redo(d,['replica_power.csv'],'replica_power.py')
 execute(d,'test_lock.py')
 if (d/'tests/results.json').is_file():execute(d,'reserve.py','replay')
 else:execute(d,'reserve.py','check')
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',nargs='?',default='full',choices=['integrity','diagnostics','full']);args=p.parse_args()
 start=time.monotonic();m=integrity()
 if args.mode!='integrity':
  with tempfile.TemporaryDirectory(prefix='kepler-relay-')as path:
   root=Path(path);stage(root,m);rebuild(root,args.mode)
 print('Offline',args.mode,'completed in',round(time.monotonic()-start,2),'seconds',flush=True)
if __name__=='__main__':main()
