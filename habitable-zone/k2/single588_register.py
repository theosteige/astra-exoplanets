"""Immutable C17 assignment and prediction for the EPIC 212621588 single."""
from pathlib import Path
from functools import lru_cache
import ast,csv,json
from acquire import A,D,LOCK,product,sample,sha,stamp,write
from single588_test import E,F,ROOT,REG,GRID,RED,REFERENCE,STEP
from optics_register import SEAL as OTHER_SEAL, RECORD as OTHER_RECORD,pack,urls
from isolated_plan import BASE,PLAN,SPLIT
SEAL=REG/'seal.json';RECORD=REG/'registration.json'
OTHER='10ffdb6c7bfa2d3a6dc44ffbee137b5f5e5e2e1a742934cb01e4a710bcd40615'
def inputs():
 todo=set(Path().glob('isolated_*.py'))|set(Path().glob('single588_*.py'))|{Path('run_isolated.py')}
 files=set()
 while todo:
  p=todo.pop()
  if p in files or not p.is_file()or p.name in ('discover.py','catalogue.py'):continue
  files.add(p)
  for q in ast.walk(ast.parse(p.read_bytes())):
   if isinstance(q,ast.ImportFrom):todo.add(Path((q.module or '').split('.')[0]+'.py'))
   if isinstance(q,ast.Import):todo.update(Path(i.name.split('.')[0]+'.py')for i in q.names)
 files.update([Path('sequence_k2.cpp'),Path('requirements_212609826.txt'),Path('requirements.txt'),Path('ISOLATED_SEARCH.md'),REG/'protocol.md'])
 files.update(D/q for q in ('split.json','sample.csv','history.csv','stellar.csv','stellar_context.json','pdc.json','pdc_inputs.csv','inputs.csv','inputs.json','everest/split.json','everest/sample.csv','optics/sample.csv','optics/analog.csv'))
 files.update(Path('findings')/q for q in ('identifier_hits.csv','pairs.csv','latek/identifier_hits.csv'))
 for folder in (BASE,F,ROOT,D/'latek',D/'everest2'):
  files.update(p for p in folder.iterdir()if p.is_file()and p.suffix in ('.csv','.json'))
 return sorted(files|{OTHER_SEAL,OTHER_RECORD})
def register():
 if not __debug__:raise RuntimeError('assertions are required')
 if SEAL.exists()or RECORD.exists():raise RuntimeError('cannot overwrite the registration')
 assert sample()[E].train==(6,)and sample()[E].test==(17,)and sample()[E].tid=='178943458'
 assert not any(int(x['epic'])==E for x in csv.DictReader((D/'history.csv').open()))
 prior=json.loads(OTHER_RECORD.read_bytes())
 assert sha(OTHER_SEAL.read_bytes())==OTHER and sha(OTHER_RECORD.read_bytes())==json.loads(OTHER_SEAL.read_bytes())['registration_sha256']
 rows=list(csv.DictReader((ROOT/'shared.csv').open()))
 analogs=[int(x['epic'])for x in rows]
 assert len(set(analogs))==54 and not set(analogs)&set(sample())
 assert [int(x['epic'])for x in rows if x['shared']=='True']==prior['analogs']
 assert all(float(x[q])>300. for x in rows for q in x if q.startswith('arcsec_'))
 assert not (A/'optics_test').is_dir()and not (A/'single588_test').is_dir()
 keys=set(map(str,[E]+analogs))
 for f in A.rglob('*'):
  if f.is_file()and ('_17.'in str(f)or'_17_'in str(f)or'c17'in str(f)):
   if any(e in str(f)for e in keys):raise ValueError('earlier data '+str(f))
 heads=json.loads((ROOT/'heads.json').read_bytes())
 for k,u in urls(E).items():assert heads[k]['url']==u and heads[k]['length']==0 and heads[k]['http']==200
 a=next(csv.DictReader((F/'shape_stress.csv').open()));assert a['source']=='SAP_64'and a['prior']=='broad'
 q=dict(epic=E,tic=178943458,train=[6],test=17,split=LOCK,latek=SPLIT,prior_control_design=OTHER,analogs=analogs,shared=prior['analogs'],
   products={str(e):urls(e)for e in [E]+analogs},grid=dict(first=float(GRID[0]),last=float(GRID[-1]),step=STEP,n=len(GRID)),
   epoch_bkjd=float(a['epoch_bkjd_50']),duration_d=float(a['duration_d_50']),probability=float(a['p_in_c17']),
   normalized_depths_ppm=REFERENCE,reductions=RED,warning='Single-event prior. No measured clock or established planet. 36 control stars are shared with the 212563850 analysis. Adjudicate before computing aliases.',
   inputs={str(p):sha(p.read_bytes())for p in inputs()})
 write(RECORD,pack(q));write(SEAL,pack(dict(epic=E,test=17,utc=stamp(),registration_sha256=sha(RECORD.read_bytes()))))
 print('Seal',sha(SEAL.read_bytes()),'registration',sha(RECORD.read_bytes()),'inputs',len(q['inputs']))
 authorized(sha(SEAL.read_bytes()))
@lru_cache()
def authorized(digest):
 if not __debug__ or len(digest)!=64 or digest!=sha(SEAL.read_bytes()):raise RuntimeError('exact seal digest required')
 x=json.loads(SEAL.read_bytes())
 if x['registration_sha256']!=sha(RECORD.read_bytes())or x['epic']!=E or x['test']!=17:raise RuntimeError('wrong registration')
 q=json.loads(RECORD.read_bytes())
 if q['epic']!=E or q['test']!=17 or q['train']!=[6]or q['split']!=LOCK or q['prior_control_design']!=OTHER:raise RuntimeError('wrong experiment')
 assert sample()[E].test==(17,)and sample()[E].train==(6,)and '212563850'not in q['products']and'212563954'not in q['products']
 for k,v in q['inputs'].items():
  if v!=sha(Path(k).read_bytes()):raise RuntimeError('changed input '+k)
 return q
if __name__=='__main__':register()
