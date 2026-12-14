"""Recreate both published discovery runs and their controls in scratch space."""
import os
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
 os.environ[var]='1'
import argparse,contextlib,csv,gzip,hashlib,io,json,math,shutil,sys,tempfile,time
from pathlib import Path
from discovery import BASE,H,acquire,allocation,loaded,load,sha,digest
import detect,filtering,evidence,resilient,injections,control_check
COMMIT='6a847fef299b9f3b6730e4581b9831d49dc6750e'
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
def products():
 p=BASE/'discovery_results.jsonl.gz'
 if p.is_file():
  with gzip.open(p,'rt')as stream:r={k:s.encode()for k,s in map(json.loads,stream)}
 else:r={str(p.relative_to(BASE)):p.read_bytes()for folder in ['scan','second','injected','injected_second']for p in (BASE/folder).glob('*.json')}
 assert len(r)==512
 return r
def receipts():
 r,f=allocation()
 summary=load(BASE/'receipt_summary.json')
 p=BASE/'receipts.jsonl.gz';raw=gzip.decompress(p.read_bytes())
 assert digest(p)==summary['receipt_sha256'] and sha(raw)==summary['uncompressed_sha256']
 rec={a['KIC']:a for a in map(json.loads,raw.splitlines())}
 assert list(rec)==list(r)
 h=hashlib.sha256();hashes=set();samples=size=0
 for k,z in rec.items():
  assert z['allocation']==H and z['release']==COMMIT
  v={int(i['quarter']):i for i in f[k]}
  assert len(z['sources'])==len(v)and {e['q'] for e in z['sources']}==set(v)
  for e in z['sources']:
   w=v[e['q']];key=w['key'];s=e['sha256']
   assert e['kic']==k and w['role']=='train' and e['DATA_REL']==25
   assert e['requested']>'2026-12-14T02:42:07'and e['checksums']>=2
   assert e['url'] in ['https://stpubdata.s3.amazonaws.com/'+key,'https://archive.stsci.edu/missions/kepler/'+key.split('/public/',1)[1]]
   assert e['bytes']==int(w['expected'])and len(s)==64 and s not in hashes
   hashes.add(s);samples+=e['selected'];size+=e['bytes']
   h.update((s+'  '+key+'\n').encode())
 assert h.hexdigest()==summary['source_manifest']and len(hashes)==2442
 assert samples==summary['samples']==8079348 and size==summary['expected_bytes']==1031328000
 return rec,hashes
def validate_data(disk,k,receipt):
 z=load(disk/f'{k}.json')
 for tag in ('release','allocation','KIC','array_sha256'):assert z[tag]==receipt[tag],(k,tag)
 assert len(z['sources'])==len(receipt['sources'])
 for (a,t,s,p),b in zip(loaded(k,disk),receipt['sources'],strict=True):
  for tag in ('sha256','kic','q','bytes','selected','DATA_REL','CROWDSAP','TSTART','TSTOP'):
   assert a[tag]==b[tag],(k,tag)
  assert len(t)==len(s)==len(p)==b['selected']
def refetch(root,receipts0):
 r,f=allocation();ref=root/'reference';disk=root/'derived';ref.mkdir();disk.mkdir()
 for k,row in r.items():
  (ref/f'{k}.json').write_text(json.dumps(receipts0[k]))
  acquire(k,row,f[k],disk,COMMIT,reference=ref)
 return disk
def run(root,disk,exact=False,fetch=False):
 assert __debug__
 t=time.monotonic()
 archived=products()
 checks,_=receipts()
 if fetch:
  assert disk is None
  disk=refetch(root,checks)
 if disk is None:raise ValueError('Use --disk DIR or explicitly opt in to --fetch')
 for k,z in checks.items():validate_data(disk,k,z)
 print('All original discovery array hashes match',len(checks),flush=True)
 # Build the sparse pair enumerator in temporary storage, leave source directories untouched.
 shutil.copyfile(BASE/'pairs.c',root/'pairs.c')
 original=detect.BASE
 try:
  detect.BASE=root;detect.built.cache_clear();detect.built()
 finally:detect.BASE=original
 prior=filtering.estimate
 try:
  for search,table,control,inject in [('scan','evidence.csv.gz','controls.json','injected'),('second','resilient.csv.gz','controls_second.json','injected_second')]:
   if search=='second':resilient.start()
   out=root/search
   detect.run(argparse.Namespace(start=1,end=220,out=out,disk=disk,rich=False))
   assert len(list(out.glob('*.json')))==220
   for p in out.glob('*.json'):compare(p,archived[f'{search}/{p.name}'],exact)
   evidence.run_all(out,root/table,1,220,disk)
   compare(root/table,(BASE/table).read_bytes(),exact)
   control_check.check(out,disk,root/control)
   compare(root/control,(BASE/control).read_bytes(),exact)
   injections.run(root/inject,disk)
   assert len(list((root/inject).glob('*.json')))==36
   for p in (root/inject).glob('*.json'):compare(p,archived[f'{inject}/{p.name}'],exact)
   print('Matched 220 stars, seven positives, all profiles and 36 injections for',search,round(time.monotonic()-t,2),'seconds',flush=True)
 finally:filtering.estimate=prior
 print('Discovery runs complete',round(time.monotonic()-t,2),'seconds',flush=True)
if __name__=='__main__':
 parser=argparse.ArgumentParser()
 group=parser.add_mutually_exclusive_group(required=True)
 group.add_argument('--disk',type=Path);group.add_argument('--fetch',action='store_true')
 parser.add_argument('--exact',action='store_true')
 args=parser.parse_args()
 with tempfile.TemporaryDirectory(dir=BASE.parent,prefix='discovery-check-')as work:
  run(Path(work),args.disk,args.exact,args.fetch)
