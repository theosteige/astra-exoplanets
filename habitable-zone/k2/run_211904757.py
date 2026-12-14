"""Check the K2 candidate package and replay the named public tests."""
import argparse,csv,hashlib,json,os,subprocess,sys
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
 os.environ[key]='1'
os.chdir(Path(__file__).resolve().parent)
BASE=Path('findings/secondary/211904757')
TEST=BASE/'c16'
SEAL='fb5204924d62f12499d58f4634986683e71d96c9afb20b1c154f6d23b0842b49'
REG='5e53b0ce11289fd4acf4168a6f9d48dfd7df77ba5f7e1fa3c0a984c874b098a8'
RESULT='66b1fcb535ca49f0496c6d8a85b33df37e753ea2301bddd98c08cbb3b03148da'
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rows(rel):return list(csv.DictReader((BASE/rel).open()))
def check():
 if not __debug__:raise RuntimeError('Use Python with assertions enabled')
 assert digest(TEST/'seal.json')==SEAL
 assert digest(TEST/'registration.json')==json.loads((TEST/'seal.json').read_bytes())['registration_sha256']==REG
 r=json.loads((TEST/'registration.json').read_bytes())
 for name,h in r['inputs'].items():assert digest(name)==h,name
 assert digest(TEST/'result.json')==RESULT
 test=json.loads((TEST/'result.json').read_bytes())
 assert test['seal_sha256']==SEAL and test['outcome']=='recovery'
 assert min(q['time']for q in test['sources'].values())>json.loads((TEST/'seal.json').read_bytes())['utc']
 manifest=BASE/'integrity.json'
 if manifest.exists():
  for name,h in json.loads(manifest.read_bytes()).items():assert digest(name)==h,name
 assert digest(BASE/'joint/posterior.csv')=='b4c8ec5194a9bb85ae1f125e4702a7531958e3eedd1ba1340b9cba57c000a0d8'
 for m in rows('joint/posteriors.csv'):
  f='joint/'+m['model']+'.csv'
  assert digest(BASE/f)==m['sha256']and len(rows(f))==4096
 assert [int(r['cycle'])for r in rows('joint/events.csv')]==[0,1,2,36,37,38,42,43]
 assert len(rows('controls/products.csv'))==96
 assert len(rows('exofop/attachments.csv'))==4
 assert len(rows('camera/prf_events.csv'))==8
 assert min(float(r['delta'])for r in rows('camera/positive_exclusion.csv'))>42.
 assert len(rows('eclipse/phase_summary.csv'))==6
 assert any(q['divisor']=='30' and q['n']=='202' for q in rows('eclipse/single_subharmonics.csv'))
 print('Verified frozen K2 recovery, joint clocks, pixel products and diagnostic tables.',flush=True)
def run(*parts):
 print('Running',*parts,flush=True)
 subprocess.run([sys.executable,'-u',*map(str,parts)],check=True)
def replay():
 Path('tmp').mkdir(exist_ok=True)
 run('verify_controls.py','--refit','--retrieve')
 run('verify_211904757.py',SEAL,'--refit','--retrieve')
 run('clock_211904757.py','--timeseries')
 run('pixels_211904757.py')
 run('difference_211904757.py')
 run('prf_211904757.py')
 run('injections_211904757.py','--inject')
 run('motion_211904757.py')
 run('neighbor_211904757.py')
 run('wings_211904757.py')
 run('compare_fetch_211904757.py')
 run('detector_211904757.py')
 run('control_stack_211904757.py')
 run('centroid_211904757.py')
 run('collateral_211904757.py')
 run('eclipse_211904757.py','--all-phases')
 run('alias_211904757.py')
 check()
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--reproduce',action='store_true',help='Replay the public archival products and the adjudication')
 parser.add_argument('--selection',action='store_true',help='Rebuild the detector roster using the original local archive/nasa_k2.csv snapshot')
 opt=parser.parse_args()
 check()
 if opt.selection:run('comparison_211904757.py')
 if opt.reproduce:replay()
