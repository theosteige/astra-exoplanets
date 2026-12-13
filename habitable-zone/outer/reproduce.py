"""Audit the compact cool-host evidence and optionally reprocess public measurements.
Run inside the evidence directory. All reprocessing writes to an isolated temporary copy.
"""
from pathlib import Path
import argparse,csv,hashlib,datetime,gzip,json,math,os,shutil,tempfile,sys,subprocess
ROOT=Path(__file__).resolve().parent
def sig(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(path):
 with open(path,newline='')as h:return list(csv.DictReader(h))
def audit():
 evidence=Path('evidence.sha256.json')
 if evidence.exists():
  for key,checksum in json.loads(evidence.read_bytes()).items():
   assert sig(key)==checksum,key
  print('Evidence files verified',sig(evidence),flush=True)
 release=json.loads(Path('split.sha256.json').read_bytes())
 portable=json.loads(Path('portable.sha256.json').read_bytes())['files'] if Path('portable.sha256.json').exists()else{}
 for k,v in release.items():
  if k!='utc':assert sig(k)==portable.get(k,v),k
 a=json.loads(Path('toi5709/freeze.json').read_bytes())
 assert sig('toi5709/freeze.json')=='5fb1ff464e6a709e88d96a94a73dcaa39a472c82d6a6438926df217400b0da09'
 for k,v in a['files'].items():assert sig(k)==v,k
 for sec,v in a['discovery'].items():
  x=json.loads(Path(f'observations/286813592/{int(sec):03d}.json').read_bytes())
  for k,q in v.items():assert x[k]==q,(sec,k)
 for name in ['ztf.meta','s72_coverage.json']:
  t=json.loads((Path('toi5709')/name).read_bytes())['time'];assert t>a['utc']
 print('Sector split and TOI-5709 prediction verified',a['utc'],flush=True)
 if not Path('prospective/freeze.json').exists():return
 import lock_batch as L
 locked=L.verify()
 count=locked['counts']
 controls=load('prospective/clocks.csv');tests=load('prospective/tests.csv')
 assert len(controls)==sum(count.values())
 # Recompute all frozen forecasts from ranked native discovery evidence.
 import pandas as pd, io
 import acquire_tests
 skip=acquire_tests.verify()
 fresh=L.build()
 for f,d in zip(['clocks','tests'],fresh):
  k=pd.read_csv('prospective/'+f+'.csv')
  d=pd.read_csv(io.StringIO(d.to_csv(index=False)))
  pd.testing.assert_frame_equal(k,d,check_dtype=False,check_exact=False,rtol=1e-11,atol=1.e-9)
 target={(int(x['tic']),int(x['sector']))for x in tests}
 valid={(int(x['tic']),int(x['sector']))for x in load('prior_access.csv')if not x['history']}
 assert target<=valid
 assert not(set(locked['exclusions'])&set(t for t,s in target))
 print('Prospective trial clocks',count,'unique test visits',len(target),'hash',sig('prospective/freeze.json'),flush=True)
 if Path('exposures.csv.gz').exists():
  with gzip.open('exposures.csv.gz','rt',newline='') as h:observations=list(csv.DictReader(h))
  train=set();held=set()
  for r in observations:
   k=int(r['tic']),int(r['sector'])
   assert len(r['sha256'])==len(r['extracted_sha'])==64
   if r['directory']=='heldout':
    assert r['utc']>json.loads(Path('prospective/access.json').read_bytes())['utc'] and k in target and k not in skip
    assert k not in held;held.add(k)
   else:
    assert r['utc']<locked['utc']
    train.add(k)
  assert not train&held
  print('Public archive exposure hashes recorded',len(observations),'new visits',len(held),'shared visits',len(train&held),flush=True)
 if Path('heldout/tests_scored.csv').exists():
  results=load('heldout/tests_scored.csv')
  assert sorted(r['clock']for r in results)==sorted(r['clock']for r in controls)
  print('Recorded screening results',[(r['clock'],r['used'])for r in results if r['screen_hit']=='True'],flush=True)
def call(cmd):
 subprocess.run([sys.executable,'-B',*cmd],check=True,env={**os.environ,'P':'previous','OPENBLAS_NUM_THREADS':'1','VECLIB_MAXIMUM_THREADS':'1','OMP_NUM_THREADS':'1'})
def analyze_5709():
 call(['-c',"""import acquire as a
h,g=a.loadplan()
for x in g[(g.tic==286813592)&g.discovery].itertuples(index=False):
 assert a.get_one(x) in ('ok','cached')
"""])
 call(['lock5709.py','--verify'])
 call(['-c',"from fit5709 import compute; compute('recheck',17)"])
 trained=json.loads(Path('toi5709/main.json').read_bytes())
 got=json.loads(Path('toi5709/recheck.json').read_bytes())
 for k in ['lmax','period_d','t0_btjd','duration_h','ingress_fraction','depth_ppm']:
  a=trained[k]if isinstance(trained[k],list) else [trained[k]];b=got[k]if isinstance(got[k],list)else[got[k]]
  assert len(a)==len(b) and all(math.isclose(x,y,abs_tol=1.e-6,rel_tol=1.e-7)for x,y in zip(a,b)),k
 print('TOI-5709 discovery fit reproduced',flush=True)
def test_reprocess(local=None):
 expected=load(ROOT/'heldout/tests_scored.csv')
 if local is None:call(['acquire_tests.py','get'])
 else:
  for name in ('2min','qlp','spoc_ffi','cutout'):
   src=local/'heldout'/name
   if src.is_dir():shutil.copytree(src,Path('heldout')/name,dirs_exist_ok=True)
 call(['score_declared.py'])
 observed={r['clock']:r for r in load('heldout/tests_scored.csv')}
 assert len(observed)==len(expected)
 for r in expected:
  q=observed[r['clock']]
  for k in ('screen_hit','test_n','raw_n','used'):assert q[k]==r[k],(r['clock'],k,q[k],r[k])
  for k in ('t_dln_fixed','r_dln_fixed','u_dln_fixed','t_dln_minus','t_zc','r_zc'):
   if not r[k]:assert not q[k]
   else:assert math.isclose(float(q[k]),float(r[k]),abs_tol=.0001,rel_tol=1.e-6),(r['clock'],k)
 print('Held-out decisions and primary fitted scores reproduced',flush=True)
def diagnostic_475(local=None):
 dest=Path('heldout');dest.mkdir(exist_ok=True)
 shutil.copyfile(ROOT/'heldout/tests_scored.csv',dest/'tests_scored.csv')
 path=Path('heldout/qlp/100608026/087.npz')
 if not path.exists():
  if local is None:
   call(['-c',"import test_batch as z; t,o,d,h,v=z.readlock(); print(z.one((100608026,87),d,h,v))"])
  else:
   path.parent.mkdir(parents=True,exist_ok=True)
   for ext in ['.npz','.json']:shutil.copyfile(local/path.with_suffix(ext),path.with_suffix(ext))
 if local is None:
  call(['-c',"""import acquire as a
h,g=a.loadplan()
for r in g[(g.tic==100608026)&g.discovery].itertuples(index=False):
 assert a.get_one(r)in ('ok','cached')
"""])
 else:shutil.copytree(local/'observations/100608026',Path('observations/100608026'),dirs_exist_ok=True)
 call(['alias475.py'])
 import pandas as pd
 for name in ['per_clock.csv','per_event.csv','crossings.csv']:
  old=pd.read_csv(ROOT/'alias475'/name);new=pd.read_csv(Path('alias475')/name)
  pd.testing.assert_frame_equal(old,new,check_dtype=False,check_exact=False,rtol=1.e-5,atol=1.e-4)
 print('TOI-475 period-alias diagnosis reproduced',flush=True)
def run():
 ap=argparse.ArgumentParser()
 ap.add_argument('--fetch-5709',action='store_true',help='Re-download and refit the five original TOI-5709 discovery sectors.')
 ap.add_argument('--fetch-475',action='store_true',help='Recheck the short-clock explanation with public TOI-475 data.')
 ap.add_argument('--fetch-tests',action='store_true',help='Re-download prospective test sectors from the original public services.')
 ap.add_argument('--photometry-root',type=Path,help='Reprocess already acquired test visits in ROOT/heldout/.')
 args=ap.parse_args();src=args.photometry_root.resolve()if args.photometry_root else None
 assert not(src and args.fetch_tests)
 os.chdir(ROOT);audit()
 if not (args.fetch_5709 or src or args.fetch_tests or args.fetch_475):return
 with tempfile.TemporaryDirectory(prefix='outer-check-',dir=ROOT)as tmp:
  path=Path(tmp)
  for f in list(ROOT.glob('*.py'))+list(ROOT.glob('*.csv'))+[ROOT/'split.sha256.json']:
   shutil.copyfile(f,path/f.name)
  for name in ('toi5709','prospective'):
   shutil.copytree(ROOT/name,path/name)
  os.chdir(path)
  try:
   if args.fetch_5709:analyze_5709()
   if src or args.fetch_tests:test_reprocess(src)
   if args.fetch_475:diagnostic_475(src)
  finally:os.chdir(ROOT)
if __name__=='__main__':run()
