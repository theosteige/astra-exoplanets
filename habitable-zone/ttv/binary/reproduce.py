"""Relocatable Kepler additional transit offline reproduction. Never retrieves sky data."""
from pathlib import Path
import argparse,csv,gzip,hashlib,io,json,os,shutil,subprocess,sys,tempfile,time
from freeze import D,digest,load,read,verify,SEAL
LOCK='095564489f9d6ee7ab8be60aa5dea7627ba0595d64173b681f1b497228f9c029'
REMOTE='3e1e67cc42a80b1d3dfe800923599523cb7c7dd5'
TEST='85680ff7edced3f19592b067b96d52adc91ceaedeeb07819de1a1d61af4d38ca'
def audit():
 with gzip.open(D/'recovery.jsonl.gz','rt')as f:rec={v['KIC']:v for v in map(json.loads,f)}
 roles=read(D/'roles.csv.gz')
 table=lambda tag:{(int(t['KIC']),int(t['quarter'])):t for t in roles if t['role']==tag}
 return rec,table('train'),table('test')
def integrity():
 manifest=load(D/'binary_manifest.json')
 assert __debug__ and manifest['allocation']==LOCK and manifest['remote']==REMOTE
 for n,h in manifest['files'].items():
  t=D/n
  assert t.resolve().is_relative_to(D)and not t.is_symlink()and digest(t)==h,n
 assert verify()==LOCK and set(SEAL)<=set(manifest['files'])
 from near_test import check
 assert len(check())==10
 rec,train,test=audit()
 assert all(x['checksums']==3 and x['DATA_REL']==25 for v in rec.values() for x in v['sources'])
 assert all(r==load(D/f'derived/{k}.json') and r['product']==digest(D/f'derived/{k}.npz') for k,r in rec.items())
 for p in (D/'prior').glob('*/*.csv.meta.json'):
  assert digest(p.with_suffix('').with_suffix(''))==load(p)['sha256']
 assert len(rec)==10 and len(train)==126 and len(test)==24 and set(test).isdisjoint(train)
 from test_lock import verify_test
 h,series=verify_test(D);assert h==TEST==manifest['test']
 assert set(series)=={'8845205'} and set(load(D/'forecast/lock.json')['inputs'])<=set(manifest['files'])
 u=load(D/'unlock.json');t=load(D/'tests/started.json');r=load(D/'tests/results.json')
 assert h==r['lock']==t['lock']==u['sha256'] and r['release']==u['remote']==t['release']==manifest['test_remote']
 assert u['confirmed_utc']==t['remote_utc'] and t['utc']>=t['remote_utc']>load(D/'forecast/lock.json')['utc']
 allowed={8845205};qset={6,9,12,15}
 assert {p.name for p in (D/'tests').iterdir()}=={'8845205','started.json','results.json'}
 base=D/'tests/8845205';assert {v.stem for v in base.glob('*.json')}=={f'q{q:02d}' for q in qset}
 assert all(v.suffix in {'.npz','.json'} and int(v.stem[1:])in qset for v in base.iterdir())
 for q in qset:
  z=load(base/f'q{q:02d}.json');assert z['requested']>=t['utc'] and z['q']==q and z['lock']==h and z['release']==t['release']
  if z.get('unavailable'):continue
  j=test[8845205,q]
  assert z['kic']==8845205 and z['checksums']==3 and z['expected_bytes']==int(j['expected'])
  assert z['product']==digest(base/f'q{q:02d}.npz') and z['sha256']==r['outcomes']['8845205']['source_hashes'][str(q)]
  assert z['etag']==j['etag'] and z['received']>=z['requested']
 assert set(r['outcomes'])=={'8845205'} and set(r['outcomes']['8845205']['tests'])=={'1','-1','0'}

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
 assert count==426956 and seen==set(train)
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
 for k,w in load(D/'prior_sources.json').items():
  assert digest(D/'prior'/k/'screen.json')==w['screen']
  for v,meta in w['receipts'].items():
   assert load(D/'prior'/k/(v+'.meta.json'))==meta
 print('Verified',len(manifest['files']),'files. Reused 126 discovery quarters and isolated the four Kepler-560 test assignments. The other 20 remain closed.',flush=True)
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
 if mode=='full':
  redo(d,['scan'],'scan.py','search')
  redo(d,[prefix+size for prefix in ['positive','negative']for size in ['13','16','23']],'scan.py','inject')
 redo(d,['calendar_screen.csv.gz'],'calendar_screen.py','publish')
 redo(d,['evidence.csv.gz','evidence_controls.json'],'evidence.py')
 redo(d,['evidence_stress.csv','evidence_detail.json.gz'],'checkpoint.py')
 redo(d,['external.csv'],'external.py')
 redo(d,['neighbor_flags.json'],'near_test.py')
 redo(d,['spacecraft.csv','spacecraft.json.gz'],'spacecraft.py')
 redo(d,['reference.csv','reference.json.gz'],'reference.py')
 redo(d,['discovery_geometry.csv'],'geometry_check.py')
 redo(d,['phase560.csv','phase560.json'],'phase560.py')
 redo(d,['refit560.csv','refit560_rolls.csv'],'refit560.py')
 redo(d,['injection_rows.csv','discovery_grids.csv','control_rows.csv'],'injection_summary.py')
 redo(d,['anchor_test.csv'],'anchor_test.py')
 redo(d,['efficiency.csv','efficiency_by_fit.csv','rejected.csv'],'efficiency.py')
 redo(d,['clock'],'clock.py')
 redo(d,['noise560.json'],'predictive.py')
 redo(d,['forecast_power.csv.gz','forecast_power.json'],'forecast_power.py')
 redo(d,['calibration.json'],'calibrate.py')
 execute(d,'test_lock.py')
 execute(d,'reserve.py','replay')
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',nargs='?',default='full',choices=['integrity','diagnostics','full']);args=p.parse_args()
 start=time.monotonic();m=integrity()
 if args.mode!='integrity':
  with tempfile.TemporaryDirectory(prefix='kepler-binary-')as path:
   root=Path(path);stage(root,m);rebuild(root,args.mode)
 print('Offline',args.mode,'completed in',round(time.monotonic()-start,2),'seconds',flush=True)
if __name__=='__main__':main()
