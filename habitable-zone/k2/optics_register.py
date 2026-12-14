"""Freeze the whole-window C17 search and the comparison-star experiment."""
from pathlib import Path
from functools import lru_cache
import ast,csv,json
from acquire import A,D,LOCK,product,sample,sha,stamp,write
from check_products import address
from optics_plan import ROOT
from optics_test import E,F,REG,GRID,RED,REFERENCE,STEP
from optics_single import N
SEAL=REG/'seal.json';RECORD=REG/'registration.json'
def pack(v):return (json.dumps(v,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()
def urls(e):
 return {'K2SFF':'https://archive.stsci.edu/hlsps/'+product(e,17),'FCOR':address(e,17,'ever'),'mission':address(e,17,'mast')}
def inputs():
 todo=set(Path().glob('optics_*.py'));todo.add(Path('run_optics.py'));files=set()
 while todo:
  f=todo.pop()
  # Legacy catalog acquisition commands are unused. Read frozen rows and hashes.
  if f in files or not f.is_file()or f.name in ('discover.py','catalogue.py'):continue
  files.add(f)
  for node in ast.walk(ast.parse(f.read_bytes())):
   if isinstance(node,ast.ImportFrom):todo.add(Path((node.module or '').split('.')[0]+'.py'))
   if isinstance(node,ast.Import):todo.update(Path(i.name.split('.')[0]+'.py')for i in node.names)
 files.update([Path('sequence_k2.cpp'),Path('requirements_212609826.txt'),Path('requirements.txt'),Path('OPTICS_SEARCH.md'),REG/'protocol.md'])
 files.update(D/q for q in ('split.json','sample.csv','history.csv','stellar.csv','stellar_context.json','pdc.json','pdc_inputs.csv','inputs.csv','inputs.json','everest/split.json','everest/sample.csv'))
 files.update(Path('findings')/q for q in ('identifier_hits.csv','pairs.csv'))
 for folder in (ROOT,F.parent,F):
  files.update(p for p in folder.iterdir()if p.is_file()and p.suffix in ('.csv','.json'))
 return sorted(files)
def register():
 if not __debug__:raise RuntimeError('Python assertions required')
 if SEAL.exists()or RECORD.exists():raise RuntimeError('cannot rewrite registration')
 assert all(sample()[i].train==(6,)and sample()[i].test==(17,)for i in (E,N))
 assert sample()[E].tid=='178973368'
 known=[x for x in csv.DictReader((D/'history.csv').open())if int(x['epic'])==E]
 assert len(known)==1 and float(known[0]['pl_orbper'])==14.311
 analogs=[int(x['epic'])for x in csv.DictReader((ROOT/'analog.csv').open())]
 assert len(set(analogs))==36 and not set(analogs)&set(sample())
 # Check filenames, not measurements. C17 was never allocated to training
 # for either component and no ancillary products for these stars are opened.
 assert not (A/'optics_test').is_dir()
 keys=set(map(str,[E,N]+analogs))
 for f in A.rglob('*'):
  if not f.is_file():continue
  for e in keys:
   if e in str(f)and ('_17.'in str(f)or'_17_'in str(f)or'c17'in str(f)):raise ValueError('previous access '+str(f))
 heads=json.loads((ROOT/'heads.json').read_bytes())
 for k,u in urls(E).items():
  assert heads[k]['url']==u and heads[k]['length']==0 and heads[k]['http']==200
 params=next(csv.DictReader((F/'shape_stress.csv').open()))
 assert params['source']=='SAP_64'and params['prior']=='broad'
 q=dict(epic=E,tic=178973368,companion_excluded=N,train=[6],test=17,split=LOCK,known=known,analogs=analogs,
   products={str(e):urls(e)for e in [E]+analogs},grid=dict(first=float(GRID[0]),last=float(GRID[-1]),step=STEP,n=len(GRID)),
   epoch_bkjd=float(params['epoch_bkjd_50']),duration_d=float(params['duration_d_50']),probability=float(params['p_in_c17']),
   normalized_depths_ppm=REFERENCE,reductions=RED,warning='Single-event prior conditional on the primary. No measured period. No evidence yet from C17. Timing choices after decision in optics_aliases.py only.',
   inputs={str(p):sha(p.read_bytes())for p in inputs()})
 write(RECORD,pack(q));write(SEAL,pack(dict(epic=E,test=17,utc=stamp(),registration_sha256=sha(RECORD.read_bytes()))))
 print('Seal',sha(SEAL.read_bytes()),'registration',sha(RECORD.read_bytes()),'inputs',len(q['inputs']))
 authorized(sha(SEAL.read_bytes()))
@lru_cache()
def authorized(digest):
 if not __debug__ or len(digest)!=64 or digest!=sha(SEAL.read_bytes()):raise RuntimeError('seal digest required')
 x=json.loads(SEAL.read_bytes())
 if x['registration_sha256']!=sha(RECORD.read_bytes())or x['epic']!=E or x['test']!=17:raise RuntimeError('wrong registration')
 q=json.loads(RECORD.read_bytes())
 if q['epic']!=E or q['test']!=17 or q['train']!=[6]or q['split']!=LOCK or q['companion_excluded']!=N:raise RuntimeError('wrong experiment')
 assert sample()[E].test==(17,)and sample()[E].train==(6,)and str(N)not in q['products']
 for k,v in q['inputs'].items():
  if v!=sha(Path(k).read_bytes()):raise RuntimeError('changed input '+k)
 return q
if __name__=='__main__':register()
