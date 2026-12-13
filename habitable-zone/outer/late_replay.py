"""Audit, refetch and replay the late-K sensitivity run inside an isolated subdirectory."""
from pathlib import Path
import argparse,json,gzip,os,sys,csv,math,hashlib,shutil,tempfile
from types import SimpleNamespace
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from extra_reproduce import sig,rows,compare,ROOT
def audit():
 import late_roster,late_lock,late_scan,deep_rank
 for m in ['evidence.sha256.json','extra.sha256.json','late.sha256.json']:
  for f,h in json.loads(Path(m).read_bytes()).items():assert sig(f)==h,f
 late_lock.setup()
 r=late_roster.check();doc=late_lock.lb.verify()
 a,b=late_lock.build();compare('late/prospective/clocks.csv',a);compare('late/prospective/tests.csv',b)
 import late_forecast
 alt,epochs=late_forecast.alternatives(a)
 compare('late/prospective/alias_clocks.csv',alt);compare('late/prospective/alias_epochs.csv',epochs)
 inputs={int(r['tic']):r for r in rows('late/summary.csv')}
 ref=deep_rank.references();n=Counter();kept=set()
 with gzip.open('late/survey.jsonl.gz','rb')as f:
  for line in f:
   x=json.loads(line);tic=x['tic']
   assert hashlib.sha256(line.rstrip(b'\n')).hexdigest()==inputs.pop(tic)['sha256']
   assert r['utc']<x['utc']<doc['utc']
   n.update(x['counts']);n['stars']+=1;n['visits']+=len(x['sectors']);n['peaks']+=len(x['peaks']);n['screen']+=len(x['screen'])
   for j,y in enumerate(x['screen']):
    note,tied=deep_rank.match(y,ref[tic]);assert y['tied']==tied and y['known']==note
    assert late_scan.eligible(y)==y['usable']
    d='dip'if y['sign']>0 else'bright'
    n['screen_'+d]+=1
    if y['usable']:kept.add(f'{d}_{tic}_{j}');n['usable_'+d]+=1
 assert n==Counter(json.loads(Path('late/summary.json').read_bytes()))and not inputs
 assert kept==set(a.loc[a.type!='control','clock'])
 with gzip.open('late/exposure_index.csv.gz','rt')as f:index=list(csv.DictReader(f))
 train=set();hold=set()
 for item in index:
  k=int(item['tic']),int(item['sector'])
  if item['role']=='test':
   assert item['utc']>doc['utc'];hold.add(k)
  else:
   assert item['utc']<doc['utc'];train.add(k)
 assert len(train|hold)==len(index) and not(train&hold)and len(train)==n['visits']
 assert hold<=set(zip(b.tic,b.sector))
 old=set()
 for p in ['prospective/clocks.csv','deeper/stars.csv','speculoos/clocks.csv']:
  old.update(int(x['tic'])for x in rows(p))
 assert not(set(a.tic)&old)
 print('Verified',dict(n),'reserved acquisitions',len(hold),'trigger counts',doc['counts'],flush=True)
 return index
def test_again(local):
 import late_lock as ll,late_controls,pandas as pd
 ll.setup()
 if not local:ll.test.get()
 else:
  for k in ['qlp','2min','spoc_ffi','cutout']:
   p=Path('late/heldout')/k
   if (local/p).is_dir():shutil.copytree(local/p,p)
 ll.scorer.run()
 late_controls.run()
 path=Path('late/heldout/tests_scored.csv')
 a=pd.read_csv(ROOT/path);b=pd.read_csv(path)
 fields=['clock','used','test_n','raw_n','screen_hit','t_zc','r_zc','t_dln_fixed','r_dln_fixed','t_dln_minus','u_dln_fixed']
 fields+=[k for k in ['n_exceed','n_reverse_exceed','n_comparable_exceed']if k in a]
 pd.testing.assert_frame_equal(a[fields],b[fields],check_dtype=False,check_exact=False,rtol=1e-6,atol=.0001)
 compare('late/control_diagnostic.csv')
 import late_power
 late_power.run();compare('late/injection_offsets.csv');compare('late/injection_summary.csv')
 import late_host_check
 late_host_check.run()
 for name in ['late/s67_timing.csv','late/s67_inner.csv','late/s67_inner_events.csv']:compare(name)
 print('All registered bright-host decisions and control diagnostics reproduced.',flush=True)
def discovery(idx,local,all_stars):
 import late_scan,deep_rank,acquire,tglc
 targets={int(r['tic'])for r in rows('late/prospective/clocks.csv')if r['type']!='control'}
 visits=[q for q in idx if q['role']=='discovery'and(all_stars or int(q['tic'])in targets)]
 split={(x['tic'],x['sector']):x for x in rows('split.csv')};tg={(x['tic'],x['sector']):x for x in rows('tglc_plan.csv')}
 def retrieve(r):
  k=(r['tic'],r['sector']);s=split[k];p=Path(r['file'])
  assert not p.is_absolute()and '..'not in p.parts and s['role']=='discovery'and s['discovery']=='True'
  if local:
   p.parent.mkdir(parents=True,exist_ok=True)
   for ext in ['.json','.npz']:shutil.copyfile(local/p.with_suffix(ext),p.with_suffix(ext))
  elif r['method']=='tglc':assert tglc.getone(tg[k])in ('ok','cached')
  else:
   x=SimpleNamespace(tic=r['tic'],sector=r['sector'],method=r['method'],file=r['url']if r['method']=='spoc_ffi'else s['file'],discovery=True,role='discovery')
   assert acquire.get_one(x,p.parent.parent)in ('ok','cached')
  assert sig(p.with_suffix('.npz'))==r['extracted_sha']==json.loads(p.read_bytes())['extracted_sha']
 with ThreadPoolExecutor(2)as pool:list(pool.map(retrieve,visits))
 print('Acquired and verified',len(visits),'bright-host discovery arrays',flush=True)
 ref=deep_rank.references();plan=late_scan.triage.plan();hosts=late_scan.ds.info()[0]
 valid={(int(r['tic']),int(r['sector']))for r in rows('prior_access.csv')if not r['history']}
 with gzip.open('late/survey.jsonl.gz','rb')as f:
  for line in f:
   old=json.loads(line);t=old['tic']
   if not all_stars and t not in targets:continue
   new=late_scan.evaluate(t,hosts[t],[q for q in plan[t]if (t,q.sector)in valid],ref[t])
   assert old['sectors']==new['sectors']and old['counts']==new['counts']
   assert len(old['peaks'])==len(new['peaks'])and len(old['screen'])==len(new['screen'])
   for x,y in zip(old['screen'],new['screen']):
    for k in ['sign','hours','p','epoch','zc','sap_z','depthgp','rr','flux','leave','usable']:
     assert math.isclose(x[k],y[k],rel_tol=1e-6,abs_tol=1e-6),(t,k,x[k],y[k])
   print('Reproduced discovery selection',t,len(new['screen']),flush=True)
 import late_alias
 late_alias.run();compare('late/alias_diagnostic.csv')
 print('Discovery-only cycle-count comparison reproduced.',flush=True)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--local-root',type=Path)
 for option in ['--fetch-tests','--fetch-discovery','--all-stars']:ap.add_argument(option,action='store_true')
 x=ap.parse_args();cache=x.local_root.resolve()if x.local_root else None
 os.chdir(ROOT);os.environ['P']='previous'
 index=audit()
 if x.fetch_tests or x.fetch_discovery or x.all_stars:
  with tempfile.TemporaryDirectory(prefix='outer-check-late-',dir=ROOT)as f:
   tmp=Path(f)
   for pattern in ['*.py','*.cpp','*.csv','split.sha256.json']:
    for item in ROOT.glob(pattern):shutil.copyfile(item,tmp/item.name)
   for name in ['prospective','deeper','speculoos','late']:
    shutil.copytree(ROOT/name,tmp/name,ignore=shutil.ignore_patterns('native','heldout','inputs','__pycache__'))
   os.chdir(tmp)
   try:
    if x.fetch_tests:test_again(cache)
    if x.fetch_discovery or x.all_stars:discovery(index,cache,x.all_stars)
   finally:os.chdir(ROOT)
if __name__=='__main__':main()
