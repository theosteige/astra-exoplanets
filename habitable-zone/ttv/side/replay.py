"""Verify the immutable manifest, controls, and released trials without network access.

Full detector replay adds either an explicit cache path or a fresh download of
only the signed training ranges. No new test observations are requested.
"""
from recreate import *
import argparse,zipfile
TRIALS={4570168:'5902820e4eae8560e2d5d347b01763dc531b9c0efe5d5b718d9092cf01133d8b',5357887:'e55fbd2337c99de691f614210c6ca2b8a70f15e12076d20f5a6e727d85abc8a2',10844754:'53fec61da28cb886a1e4571af97ba878d843dbc21709de9bf3eeb82df6f0717a'}if BONUS else{}
RELEASE2='a3992a093ff7426b0771ae3aad274afb5ba8edd9'
CHECK=[9269042,6146676,*TRIALS] if BONUS else[5689121]
PROOFS='reserve.py predict.py verify_score.py contrast.py fixtures.py bright.py stress.py diagnostics.py alternatives.py robust.sh matches.py modern.py astro.py pages.py'.split()if BONUS else[]
def products():
 names={f'derived/{k}.npz'for k in CHECK}
 for k in TRIALS:
  lock=load(BASE/f'forecast/{k}/lock.json')
  names.update(f'tests/{k}/Q{q:02d}.npz' for q in lock['test'])
 return sorted(names)
def integrity():
 rows=(BASE/'MANIFEST.sha256').read_text().splitlines()
 entries={}
 for row in rows:
  h,name=row.split('  ',1)
  assert name not in entries and not Path(name).is_absolute()and '..'not in Path(name).parts
  path=BASE/name;assert path.resolve().is_relative_to(BASE)and not path.is_symlink()
  assert digest(path)==h,name
  entries[name]=h
 for n in CORE+SEAL+outputs()+PROOFS+['replay.py','recreate.py','released_arrays.zip']:
  assert n in entries,n
 print('Manifest',len(entries),'entries',digest(BASE/'MANIFEST.sha256'),flush=True)
def figures():
 r,f=allocation();ledger=receipts()
 counts=[('primary','injected'),('cross/profiles','cross/injected')]
 if BONUS:counts.insert(1,('second','injected_second'))
 for i,(name,inj)in enumerate(counts):
  signals=[load(BASE/name/f'{k}.json')for k in r]
  assert all(x['allocation']==H and x['discovery_arrays']==ledger[x['KIC']]['array_sha256']for x in signals)
  ctl=[x for x in signals if 'control'in x]
  tests=[load(p)for p in (BASE/inj).glob('*.json')]
  assert len(tests)==(28 if BONUS else 22)
  assert all(v['plan']==digest(BASE/'injection_plan.json')for v in tests)
  top=sum(x['control']['rank']==1 for x in ctl)
  a=sum(x['match']is not None for x in tests)
  b=sum(bool(x['match'])and x['match']['choice']==1 for x in tests)
  assert (len(ctl),top,a,b)==([(6,5,13,10),(6,5,15,11),(6,5,15,11)]if BONUS else[(1,1,10,7),(1,1,11,10)])[i]
  print(name,'rank-one calibrators',top,'of',len(ctl),'injections recovered',a,'of',len(tests),'rank one',b,flush=True)
 if BONUS:
  import reserve
  for k,h in TRIALS.items():
   assert reserve.identity(k)[0]==h
   u=load(BASE/f'tests/{k}/started.json')
   assert u['release']==RELEASE2 and u['begin']>'2026-12-14T03:56:26'
  # Header-only navigation and initial quality probes used the same training
  # intervals as the canonical extraction. No extra quarter is counted.
  for p in (BASE/'layout').rglob('*.json'):
   v=load(p);log=v.get('requests',v.get('log',[]))
   assert len(log),p
   for z in log:
    k=int(z['key'].split('-')[0]);main=ledger[k]['requests']
    assert z['status']==206 and any(all(z[x]==u[x] for x in ['key','kind','lo','hi','sha256'])for u in main),p
 return ledger
def reduced(ledger,strict):
 with tempfile.TemporaryDirectory(prefix='kb_reduced_')as folder:
  d=Path(folder);names=SEAL+CORE+PROOFS
  if BONUS:names+=['cross/intervals.json']+[f'prior/{k}/near.json'for k in TRIALS]
  copyset(d,names)
  with zipfile.ZipFile(BASE/'released_arrays.zip')as stream:
   assert sorted(stream.namelist())==products()
   for n in products():
    p=d/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(stream.read(n))
  for k in CHECK:(d/f'derived/{k}.json').write_text(json.dumps(ledger[k],indent=1)+'\n')
  check_arrays(d/'derived',{k:ledger[k]for k in CHECK})
  def run(*cmd):
   proc=subprocess.run([sys.executable,'-B',*cmd],cwd=d,capture_output=True,text=True)
   if proc.returncode:print(proc.stdout,proc.stderr,file=sys.stderr)
   proc.check_returncode()
  run('fixture.py')
  star_ix={k:str(v['index'])for k,v in allocation()[0].items()}
  for k in CHECK:
   run('detect.py','--start',star_ix[k],'--end',star_ix[k],'--out','primary')
   name=f'primary/{k}.json';compare(d/name,(BASE/name).read_bytes(),strict)
   print('Rebuilt primary',k,flush=True)
  if not TRIALS:return
  keys=list(map(str,TRIALS))
  run('stress.py',*[x+',1,primary'for x in keys])
  run('diagnostics.py',*keys);run('alternatives.py')
  run('predict.py',*[x+',1'for x in keys]);run('bright.py',*keys);run('fixtures.py',*keys)
  import reserve
  for k in TRIALS:
   for name in ['prediction.json','events.csv','grid.csv.gz','mirror.json','mirror.csv.gz','fixtures.json']:
    n=f'forecast/{k}/{name}';compare(d/n,(BASE/n).read_bytes(),strict)
   for suffix in ['1_primary','1_fields','alternatives']:
    n=f'stress/{k}_{suffix}.json';compare(d/n,(BASE/n).read_bytes(),strict)
   t=BASE/'tests'/str(k);temp=d/'tests'/str(k)
   for p in t.glob('*.json'):
    if p.name!='result.json':shutil.copyfile(p,temp/p.name)
   outcome=json.loads(json.dumps(reserve.quantify(k,temp)))
   orig=load(t/'result.json')
   if strict:assert outcome==orig,k
   else:close(outcome,orig,f'test/{k}')
   print('Fixed test',k,outcome['status'],'z',round(outcome['dip']['primary']['z'],6),'mirror z',round(outcome['mirror']['primary']['z'],6),flush=True)
def run():
 p=argparse.ArgumentParser(description=__doc__)
 g=p.add_mutually_exclusive_group()
 g.add_argument('--ledger-only',action='store_true',help='Check manifests and receipts only')
 g.add_argument('--cache',type=Path,help='Also recreate all detection and injection products from an existing derived/ folder')
 g.add_argument('--download-train',action='store_true',help='Also download and recompute the discovery tables with verified byte ranges')
 p.add_argument('--tolerant',action='store_true',help='Compare recalculated floating-point outputs to 3e-8 absolute/relative tolerance. Input hashes are always exact.')
 a=p.parse_args();t=time.monotonic()
 integrity();ledger=figures()
 if not a.ledger_only:reduced(ledger,not a.tolerant)
 if a.cache is not None or a.download_train:full(a.cache,not a.tolerant)
 print('PASS in',round(time.monotonic()-t,2),'seconds',flush=True)
if __name__=='__main__':run()
