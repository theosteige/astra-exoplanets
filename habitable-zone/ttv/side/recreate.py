"""Cold replay from the authorized discovery data in a clean temporary folder."""
import os
for n in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[n]='1'
import sys, pathlib, csv, json, gzip, math, tempfile, time, shutil, subprocess, io
from pathlib import Path
from discovery import allocation,BASE,H,RELEASE,verify,digest,loaded,load
from freeze import SEAL
from audit import validate
BONUS=H=='bc67200c5660d0e5c407e4258cffb286690a4a2565dbf73673e599ec1c3c74c3'
assert __debug__ and verify()==H
assert BONUS or H=='d2192b4b92e3677f3e3d8e2555385e52cc4a47ca2a1c71370e9fc5da9b1b7654'
assert RELEASE==('dd84442d9cee3083d65019d98a27c6d5bad8b547' if BONUS else 'cdf6a1c1bdd9af2ce92d156f6874bb6c369450ad')
CORE='ranges.py discovery.py audit.py fixture.py filtering.py pairs.c detect.py resilient.py evidence.py assess.py collisions.py common.py injections.py search.sh injection_plan.json allocation.json allocation.sha256 receipts.jsonl.gz audit.csv'.split()
if BONUS:CORE.append('process.sh')
def copyset(target,names):
 for name in sorted(set(names)):
  a,b=BASE/name,target/name
  b.parent.mkdir(parents=True,exist_ok=True)
  shutil.copyfile(a,b)
def receipts():
 stars,rows=allocation()
 with gzip.open(BASE/'receipts.jsonl.gz','rt')as stream:ledger={x['KIC']:x for x in map(json.loads,stream)}
 assert list(stars)==list(ledger)
 assert digest(BASE/'receipts.jsonl.gz')==('e56f5226cc2f265718e883c0a7bf67a27bbe8d0731c829c9d2e50e22ca395b81' if BONUS else '41041221a4a86d593b8d1fb109bda39c9e9b860e74509e77b1072cf4a0875036')
 audit=list(csv.DictReader((BASE/'audit.csv').open()))
 assert len(audit)==len(stars)
 for v in audit:
  k=int(v['KIC']);r=ledger[k];fields=validate(stars[k],rows[k],r)
  assert all(fields[x]==int(v[x])for x in fields)
  assert int(v['cadences'])==sum(q['selected']for q in r['sources'])
  assert int(v['quarter'])==len(r['sources'])
 print('Ledger',H,'tables',sum(len(x['sources'])for x in ledger.values()),'206 responses',sum(len(x['requests'])for x in ledger.values()),flush=True)
 return ledger
def check_arrays(disk,ledger):
 stars,rows=allocation()
 for k,r in ledger.items():
  current=load(disk/f'{k}.json');validate(stars[k],rows[k],current)
  for name in ('allocation','release','sources','headers','KIC','array_sha256'):
   assert r[name]==current[name],(k,name)
  for v in loaded(k,disk):pass
def outputs():
 names=['cross/intervals.json']
 patterns=['primary/*.json','injected/*.json','cross/profiles/*.json','cross/injected/*.json']
 scans=['primary','cross']
 if BONUS:
  patterns+=['second/*.json','injected_second/*.json']
  scans.append('second');names.append('cross/secondary6146676.json')
 for p in patterns:names.extend(str(a.relative_to(BASE))for a in sorted(BASE.glob(p)))
 for s in scans:names.extend([s+'.csv.gz',s+'_short.csv.gz',s+'_collisions.json'])
 return names
def close(x,y,where=''):
 if type(x) in (int,float)and type(y)in(int,float):
  if math.isclose(x,y,rel_tol=3e-8,abs_tol=3e-8):return
 if isinstance(x,dict)and isinstance(y,dict):
  assert x.keys()==y.keys(),where
  for k,v in x.items():close(v,y[k],where+'/'+str(k))
  return
 if isinstance(x,(list,tuple))and isinstance(y,(list,tuple)):
  assert len(x)==len(y),where
  for i,(v,w) in enumerate(zip(x,y)):close(v,w,where+'/'+str(i))
  return
 assert x==y,(where,str(x)[:90],str(y)[:90])
def compare(p,b,exact):
 a=p.read_bytes()
 if p.suffix=='.gz':a,b=gzip.decompress(a),gzip.decompress(b)
 if a==b:return
 if exact:raise AssertionError(str(p)+' content hash changed')
 if p.suffix=='.json':return close(json.loads(a),json.loads(b),p.name)
 def val(s):
  try:return float(s)
  except ValueError:return s
 def rows(v):return [[val(w)for w in t]for t in csv.reader(io.StringIO(v.decode()))]
 close(rows(a),rows(b),p.name)
def full(cache=None,strict=True):
 ledger=receipts();t=time.monotonic()
 with tempfile.TemporaryDirectory(prefix='kb_replay_')as directory:
  d=Path(directory);copyset(d,SEAL+CORE)
  disk=d/'derived'
  env=dict(os.environ,PY=sys.executable,PYTHONDONTWRITEBYTECODE='1')
  if cache is None:
   subprocess.run([sys.executable,'-B','discovery.py','--release',RELEASE,'--workers','2'],cwd=d,env=env,check=True)
  else:
   disk.mkdir()
   for k in ledger:
    for extension in ['json','npz']:
     name=f'{k}.{extension}';shutil.copyfile(Path(cache)/name,disk/name)
  check_arrays(disk,ledger)
  for f in ['search.sh','process.sh']if BONUS else['search.sh']:
   print('Starting',f,round(time.monotonic()-t,1),flush=True)
   subprocess.run(['/bin/sh',f],cwd=d,env=env,check=True)
  for n in outputs():compare(d/n,(BASE/n).read_bytes(),strict)
  print('Passed all',len(outputs()),'detector and control outputs in',round(time.monotonic()-t,2),'s',flush=True)
if __name__=='__main__':
 assert len(sys.argv)==2
 full(Path(sys.argv[1]))
