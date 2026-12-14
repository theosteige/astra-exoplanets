#!/usr/bin/env python3
"""Replay released Kepler tests. This entry point will never request reserve data."""
import os,sys
sys.dont_write_bytecode=True
if not __debug__:raise RuntimeError('Run with assertions enabled')
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
 os.environ[var]='1'
import datetime as dt,hashlib,argparse,csv,gzip,io,json,re,shutil,tempfile,time,zipfile,contextlib
from pathlib import Path
from collections import Counter
from discovery import H,BASE,load,digest,sha,allocation
import check_full,detect,injections,fixtures,reserve,calibrate,predict,stress,summary_stats
from check_full import close,compare
# Independent private timestamps reported back before the first attempt on each test.
RELEASES=[
 ('03:00:54','d161fe127bc1d521520a85a5975fe9ee46e284e4',{
  3545104:'04cdf8e3ee13ba45592bcf31db3f0c3acb59cc027cf0e9c7f1e962283f4303a1',
  9666798:'7bafd4784504c680f24ce95039c6411ac390b1db0c061fae42c62e12614c093d'}),
 ('03:04:00','41c2b64d7e0f6c8d5b1b492f53bb7fce049d855b',{
  4471819:'4ffcb7302e1f409c71c6b764fbdfaacaeef01e65a44275cbcc2b3d2fa5d40ca4',
  12201933:'20c62aea52be79f6055b6d72746cf827981cbd45d26fa55915f3c995153a65c2'}),
 ('03:08:49','1e55cac9838f035add1756c27a23fa2fd2c29e2f',{
  5693289:'44d14f2ab94db4e89fb8050f82ee5a8078ab44938d9a5bb7ef008254ccb6348e',
  8191404:'026d15dad3d642ea6c08f8f18668dfc71ad2913dd5d0a3a1a7e53a9d2e28a134'})]
TRIALS={k:(dt.datetime.fromisoformat('2026-12-14T'+stamp+'+00:00'),commit,h)for stamp,commit,releases in RELEASES for k,h in releases.items()}
def offline(event,values):
 if event.startswith('socket.')and event!='socket.__new__':raise RuntimeError('Network disabled in offline mode')
def manifest():
 files={}
 for line in (BASE/'MANIFEST.sha256').read_text().splitlines():
  h,n=line.split('  ',1)
  assert re.fullmatch('[0-9a-f]{64}',h)and n not in files
  p=BASE/n
  assert p.resolve().is_relative_to(BASE)and p.is_file()and not p.is_symlink(),n
  assert digest(p)==h,n
  files[n]=h
 expected={str(p.relative_to(BASE))for p in BASE.rglob('*')if p.is_file()and p.name not in ['MANIFEST.sha256','.DS_Store']and '__pycache__'not in p.parts}
 assert set(files)==expected,expected.symmetric_difference(files)
 print('Manifest',len(files),'files',digest(BASE/'MANIFEST.sha256'),flush=True)
def ledger():
 summary_stats.verify()
 community=load(BASE/'community.json')
 assert len(community)==11
 for k,v in community.items():
  for name in ['target.html','target.json']:
   m=load(BASE/'prior'/k/(name+'.meta.json'))
   assert v[name]['received']==m['received']and v[name]['sha256']==m['sha256']
  assert not (v['json_tag_fields_populated']or v['html_tag_fields_populated']or v['files'])
  if int(k)in TRIALS:
   registered=load(BASE/'forecast'/k/'lock.json')['utc']
   assert all(load(p)['received']<registered for p in (BASE/'prior'/k).glob('*.meta.json'))
   assert all(v['html_grid_lengths'][str(i)]==0 for i in [1,2,3,5,7,8,9,10])
 rows,_=allocation()
 rec,train=check_full.receipts();archive=check_full.products()
 controls=[k for k,row in rows.items()if row['category']=='control']
 print('Verified allocation',H,flush=True)
 print('2442 original discovery file receipts for',len(rows),'stars',flush=True)
 plan=load(BASE/'injection_plan.json')
 assert digest(BASE/'injection_plan.json')=='10f051be952bb57b4a979ce47d7ea082b6661c6e7cc93239d58238c03d240745'
 assert plan['plans']==injections.protocol(rows)and plan['script']==digest(BASE/'injections.py')
 for n,h in plan['detector'].items():assert digest(BASE/n)==h
 for stage,inj in [('scan','injected'),('second','injected_second')]:
  found=[]
  for k,row in rows.items():
   key=f'{stage}/{k}.json';v=json.loads(archive[key])
   assert v['KIC']==k and v['discovery_arrays']==rec[k]['array_sha256']and v['allocation']==H
   if (BASE/key).exists():assert (BASE/key).read_bytes()==archive[key]
   if k in controls:
    assert v['control']==detect.controls(row,v)
    found.append(v['control']['rank'])
  assert len(found)==7
  r=Counter();s=Counter()
  for item in plan['plans']:
   k=item['KIC'];m=json.loads(archive[f'{inj}/{k}.json'])
   assert m['plan']==digest(BASE/'injection_plan.json') and m['KIC']==k and m['sign']==item['sign']
   if m['match']:
    r['any']+=1
    if m['match']['choice']==1:r['first']+=1;s[item['sign']]+=1;r[item['rad']]+=1
  print(stage,'positive ranks',found,'injections',dict(r),'signs',dict(s),flush=True)
 assert set(TRIALS)=={int(d.name)for d in (BASE/'tests').iterdir()if d.is_dir()}
 hashes=set();names=set();nbytes=nsamples=0
 for k,(stamp,release,h)in TRIALS.items():
  lock,pred=reserve.identity(k);folder=BASE/'tests'/str(k);started=load(folder/'started.json')
  assert lock==h==started['lock']and release==started['release']
  t0=dt.datetime.fromisoformat(started['utc'])
  assert dt.datetime.fromisoformat(load(BASE/'forecast'/str(k)/'lock.json')['utc'])<stamp<t0
  assert k not in controls
  names.update([f'derived/{k}.npz',f'derived/{k}.json'])
  records=set()
  for v in pred['test']:
   p,m=reserve.paths(folder,v);z=load(m)
   assert v['role']=='test'and int(v['KIC'])==k==z['kic']
   assert z['requested']>=started['utc']and z['received']>=z['requested']
   assert z['url']in ['https://stpubdata.s3.amazonaws.com/'+v['key'],'https://archive.stsci.edu/missions/kepler/'+v['key'].split('/public/',1)[1]]
   assert z['checksums']>=2 and z['expected_bytes']==int(v['expected'])
   assert z['sha256']not in train|hashes
   nbytes+=z['expected_bytes'];nsamples+=z['valid'];hashes.add(z['sha256']);records.add(m.name)
   names.add(str(p.relative_to(BASE)))
  assert records=={p.name for p in folder.glob('q*.json')}
 assert len(hashes)==28 and nsamples==106197
 print('Disjoint tests',len(hashes),'files',nbytes,'bytes',nsamples,'cadences. Remaining sealed files',1014-len(hashes),flush=True)
 return names,rec
def selected(root,names,rec,exact):
 # Archive paths are checked against the exact forecast keys before writing in scratch.
 with zipfile.ZipFile(BASE/'released_arrays.zip')as z:
  assert set(z.namelist())==names and len(z.namelist())==len(names)
  for n in sorted(names):
   target=root/n;target.parent.mkdir(exist_ok=True,parents=True)
   assert target.resolve().is_relative_to(root)and z.getinfo(n).file_size<2_000_000
   target.write_bytes(z.read(n))
 disk=root/'derived';outcomes=[]
 for k,(stamp,release,h)in TRIALS.items():
  folder=BASE/'forecast'/str(k);trial=load(folder/'prediction.json');choice=trial['choice']
  check_full.validate_data(disk,k,rec[k])
  work=root/'prediction'/str(k)
  with contextlib.redirect_stdout(io.StringIO()):
   predict.build(k,choice,output=work,disk=disk)
   for name in ['prediction.json','grid.csv.gz','events.csv']:compare(work/name,(folder/name).read_bytes(),exact)
   model=load(work/'prediction.json')['prediction']
   expected=load(folder/'fixtures.json')['results'];observed=fixtures.check(model)
   if exact:assert expected==observed
   else:close(observed,expected)
   calibrate.run(k,folder=root/'calibration',disk=disk)
   compare(root/'calibration'/f'{k}.json',(BASE/'calibration'/f'{k}.json').read_bytes(),exact)
   stress.main(k,choice,'scan',disk,root/'stress')
   key=f'stress/{k}_{choice}_scan.json';compare(root/key,(BASE/key).read_bytes(),exact)
   trial_dir=root/'tests'/str(k)
   for p in (BASE/'tests'/str(k)).glob('*.json'):shutil.copyfile(p,trial_dir/p.name)
   result=reserve.measure(k,trial_dir)
   path=trial_dir/'result.json';expected=load(path)
   if exact:assert (json.dumps(result,indent=1,allow_nan=False)+'\n').encode()==path.read_bytes(),str(k)
   else:close(result,expected)
  s=result['result'];v=s['primary'];outcomes.append(s['status'])
  print(k,s['status'],v['n'],'events',v['quarters'],'quarters',round(v['depth'],3),'+/-',round(v['error'],3),'ppm  z',round(v['z'],4),'phase',round(v['p_phase'],5),flush=True)
 print('Test outcomes',dict(Counter(outcomes)),flush=True)
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--exact',action='store_true',help='require matching serialized numerical output, excluding gzip wrappers')
 p.add_argument('--audit',action='store_true',help='verify the inventory, chronology and hashes only')
 p.add_argument('--full',action='store_true',help='recreate both signed discovery runs in addition to the six registered tests')
 g=p.add_mutually_exclusive_group()
 g.add_argument('--disk',type=Path,help='read-only directory of all 220 reduced discovery products')
 g.add_argument('--fetch',action='store_true',help='recreate only the discovery products in temporary storage from signed URLs')
 p.add_argument('--scratch',type=Path,help='parent directory for a temporary workspace')
 a=p.parse_args()
 if bool(a.disk or a.fetch)!=a.full or a.full and a.audit:p.error('Only --full accepts and requires --disk DIR or --fetch')
 if not a.fetch:sys.addaudithook(offline)
 t=time.monotonic();manifest();names,rec=ledger()
 if not a.audit:
  with tempfile.TemporaryDirectory(dir=a.scratch,prefix='kepler-replay-')as w:
   root=Path(w).resolve();selected(root,names,rec,a.exact)
   if a.full:
    d=root/'discovery';d.mkdir()
    check_full.run(d,a.disk,a.exact,a.fetch)
 print('Verified',round(time.monotonic()-t,2),'seconds',flush=True)
if __name__=='__main__':main()
