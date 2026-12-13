"""Reproduce the denser host survey and post-lock SPECULOOS-3 observations in a fresh working directory."""
from pathlib import Path
import os,sys,hashlib,gzip,csv,json,math,argparse,tempfile,shutil,io,subprocess
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parent
def sig(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rows(p):
 with open(p,newline='')as f:return list(csv.DictReader(f))
def compare(path,new=None):
 import pandas as pd
 original=pd.read_csv(ROOT/path)
 recent=pd.read_csv(path)if new is None else pd.read_csv(io.StringIO(new.to_csv(index=False)))
 pd.testing.assert_frame_equal(original,recent,check_dtype=False,check_exact=False,rtol=1e-6,atol=1e-4)
def audit():
 import deep_inventory,deep_lock,freeze_spec,deep_rank
 for manifest in ['evidence.sha256.json','extra.sha256.json']:
  for path,sha in json.loads(Path(manifest).read_bytes()).items():assert sig(path)==sha,path
 deep_inventory.verify();deep_lock.setup();spec=freeze_spec.verify()
 assert sig('speculoos/freeze.json')=='e501a6269ef8e18677c982ecccb6436eba9718d9682075bdee626169aab4a95e'
 assert sig('deeper/prospective/freeze.json')=='e9d182e10bb0e23d94fbf55a3566be5923f8717e53694c9c465c371059473b65'
 trial,visits,doc,stars,sched=deep_lock.test.readlock()
 a,b=deep_lock.build()
 compare('deeper/prospective/clocks.csv',a);compare('deeper/prospective/tests.csv',b)
 with gzip.open('deeper/exposure_index.csv.gz','rt')as f:exposure=list(csv.DictReader(f))
 train=set();held=set()
 for x in exposure:
  k=(int(x['tic']),int(x['sector']))
  if x['role']=='discovery':assert x['utc']<doc['utc'];train.add(k)
  else:
   d=spec if k==(230741378,75)else doc
   assert x['utc']>d['utc'];held.add(k)
 assert held==doc['targets']|{(230741378,75)}
 assert len(held)==9 and len(train)==1561 and not train&held and len(train|held)==len(exposure)
 sn=rows('speculoos/ground_sources.csv')
 assert len(sn)==41 and all(x['utc']>spec['utc'] for x in sn)
 assert sum(r['time_system']=='BJD_TDB'for r in rows('speculoos/ground_inventory.csv'))==35
 assert len(rows('speculoos/s75_all_shifts.csv'))==7*255
 assert len(rows('speculoos/SPECULOOS-3_b-ground-phases.csv'))==255
 inventory={int(r['tic']):r for r in rows('deeper/source_index.csv')}
 refs=deep_rank.references();candidates=[];count=0;eligible=0
 with gzip.open('deeper/survey.jsonl.gz','rb')as f:
  for line in f:
   x=json.loads(line);tic=x['tic'];r=inventory.pop(tic)
   assert hashlib.sha256(line.rstrip(b'\n')).hexdigest()==r['sha256']
   assert x['utc']<doc['utc'] and (tic!=230741378 or x['utc']<spec['utc'])
   count+=len(x['peaks'])
   for j,y in enumerate(x['screen']):
    warning,tied=deep_rank.match(y,refs[tic]);ok=deep_rank.selection(y)
    if ok:eligible+=1
    if ok and tic!=230741378 and not tied:candidates.append((tic,j,y['sign']))
 assert not inventory and count==6855 and eligible==22 and len(candidates)==4
 for t,j,s in candidates:
  assert ('dip'if s>0 else 'bright')+f'_{t}_{j}'in set(trial.clock)
 assert not any(x['screen_hit']=='True'for x in rows('deeper/heldout/tests_scored.csv')if x['type']!='control')
 print('Verified 145 discovery stars, 1561 visits, 6855 peaks, 4 new clocks, 4 controls and 9 disjoint TESS tests.',flush=True)
 print('All 41 ground files are accounted for, including 6 quarantined files without time headers.',flush=True)
 return exposure
def make_copy(tmp):
 for f in ROOT.glob('*.py'):shutil.copyfile(f,tmp/f.name)
 for f in ROOT.glob('*.csv'):shutil.copyfile(f,tmp/f.name)
 for f in ['split.sha256.json','transit_kernel.cpp']:shutil.copyfile(ROOT/f,tmp/f)
 for name in ['prospective','deeper','speculoos']:
  shutil.copytree(ROOT/name,tmp/name,ignore=shutil.ignore_patterns('native','heldout','inputs','__pycache__'))
def test_again(local):
 import spec_get,spec_test,spec_phases,spec_stress,deep_lock,deep_control
 if local:
  shutil.copytree(local/'speculoos/inputs',Path('speculoos/inputs'))
  shutil.copytree(local/'deeper/heldout',Path('deeper/heldout'))
 else:spec_get.run()
 spec_test.tess();spec_test.ground();spec_stress.run();spec_phases.run()
 for f in ['s75.csv','s75_events.csv','s75_all_shifts.csv','s75_shift_summary.csv','ground_inventory.csv','ground_events.csv','ground.csv','mu3_timing_stress.csv','SPECULOOS-3_b-ground-phases.csv','dip_2-ground-phases.csv']:
  compare('speculoos/'+f)
 print('SPECULOOS-3 S75, ground results and timing sensitivity reproduced, including all alternate phases.',flush=True)
 deep_lock.setup()
 if not local:deep_lock.test.get()
 deep_lock.scorer.run();deep_control.run()
 import pandas as pd
 K='deeper/heldout/tests_scored.csv'
 a=pd.read_csv(ROOT/K);b=pd.read_csv(K)
 cols=['clock','test_n','raw_n','used','screen_hit','t_dln_fixed','r_dln_fixed','u_dln_fixed','t_dln_minus','t_zc','r_zc','n_exceed','n_reverse_exceed']
 pd.testing.assert_frame_equal(a[cols],b[cols],check_dtype=False,check_exact=False,rtol=1e-6,atol=1e-4)
 compare('deeper/control_diagnostic.csv')
 print('All 8 further tests and the post-test catalog control diagnostic reproduced.',flush=True)
def discovery(exposure,local,all_stars):
 import deep_scan as ds,acquire,tglc
 targets={int(x['tic'])for x in rows('deeper/prospective/clocks.csv') if x['type']!='control'}|{230741378}
 tests=[x for x in exposure if x['role']=='discovery'and(all_stars or int(x['tic'])in targets)]
 split={(x['tic'],x['sector']):x for x in rows('split.csv')}
 tglc_plan={(x['tic'],x['sector']):x for x in rows('tglc_plan.csv')}
 def get_one(r):
  f=Path(r['file']);key=(r['tic'],r['sector']);o=split[key]
  assert o['discovery']=='True'and o['role']=='discovery'
  if local:
   f.parent.mkdir(exist_ok=True,parents=True)
   for ext in ['.json','.npz']:shutil.copyfile(local/f.with_suffix(ext),f.with_suffix(ext))
  elif r['method']=='tglc':assert tglc.getone(tglc_plan[key])in ('ok','cached')
  else:
   x=SimpleNamespace(tic=r['tic'],sector=r['sector'],method=r['method'],file=r['url']if r['method']=='spoc_ffi'else o['file'],discovery=True,role='discovery')
   assert acquire.get_one(x,f.parent.parent)in ('ok','cached')
  meta=json.loads(f.read_bytes());assert sig(f.with_suffix('.npz'))==r['extracted_sha']==meta['extracted_sha'],str(f)
 with ThreadPoolExecutor(2)as pool:list(pool.map(get_one,tests))
 print('Reacquired and verified discovery arrays',len(tests),flush=True)
 valid={(int(r['tic']),int(r['sector']))for r in rows('prior_access.csv')if not r['history']}
 visits=ds.triage.plan();stars=ds.info()[0]
 with gzip.open('deeper/survey.jsonl.gz','rb')as stream:
  for data in stream:
   x=json.loads(data);tic=x['tic']
   if not all_stars and tic not in targets:continue
   seq=ds.rawseq(tic)
   assert sorted(seq)==sorted(x['sectors']),tic
   periods=ds.rank(tic,seq,stars[tic])
   results=ds.test(tic,seq,periods,[q for q in visits[tic]if(tic,q.sector)in valid],stars[tic])
   assert len(periods)==len(x['peaks'])and len(results)==len(x['screen']),tic
   for old,new in zip(x['screen'],results):
    for k in ['sign','hours','p','epoch','zc','sap_z','depthgp','leave','rr','flux']:
     assert math.isclose(old[k],new[k],rel_tol=1e-6,abs_tol=1e-6),(tic,k,old[k],new[k])
   print('Discovery fits reproduced',tic,len(periods),len(results),flush=True)
def run():
 ap=argparse.ArgumentParser();ap.add_argument('--fetch-tests',action='store_true')
 ap.add_argument('--fetch-discovery',action='store_true');ap.add_argument('--all-stars',action='store_true')
 ap.add_argument('--local-root',type=Path,help='Use already downloaded source files in this directory for the selected replay.')
 x=ap.parse_args();local=x.local_root.resolve()if x.local_root else None
 os.chdir(ROOT);os.environ['P']='previous'
 exposure=audit()
 if x.fetch_tests or x.fetch_discovery or x.all_stars:
  with tempfile.TemporaryDirectory(prefix='outer-check-extra-',dir=ROOT)as name:
   tmp=Path(name);make_copy(tmp);os.chdir(tmp)
   try:
    if x.fetch_tests:test_again(local)
    if x.fetch_discovery or x.all_stars:discovery(exposure,local,x.all_stars)
   finally:os.chdir(ROOT)
if __name__=='__main__':run()
