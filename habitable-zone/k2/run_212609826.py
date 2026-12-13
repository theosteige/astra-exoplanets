"""Verify the frozen combined K2 release or replay its named archival tests only."""
from pathlib import Path
from hashlib import sha256
import csv,json,os,subprocess,sys
for part in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
 os.environ[part]='1'
os.chdir(Path(__file__).resolve().parent)
F=Path('findings/secondary/212609826');C=F/'combined';P=F/'c17'
SEAL='1e71378aa1f63ccd794ec1d096d00b87310f88e6826944ef071130af67008ff4'
def sha(f):return sha256(Path(f).read_bytes()).hexdigest()
def check():
 assert sha(P/'seal.json')==SEAL
 assert sha(P/'registration.json')==json.loads((P/'seal.json').read_bytes())['sha256']
 for f,h in json.loads((P/'registration.json').read_bytes())['input_sha256'].items():assert sha(f)==h,f
 assert sha(P/'result.json')=='82b26d45c35a7e1beca92434993d0a6e7ec7d63b41b1948e5da86b39b1bb1d4f'
 x=json.loads((P/'result.json').read_bytes())
 assert x['outcome']=='miss'and x['primary']['primary_pass']and x['secondary']['z']<3.5
 for f,n,h in [('posterior.csv',4096,'0646b6bbfd7449af7ffef3540ab96a60ed80e32bcbb0373b35f4a7a4d8940764'),
    ('camera/guard1_posterior.csv',2048,'2d28fdb939aadc026d22a6964369f5ab156ba0ce52401f922ecd15544aea03f6'),
    ('camera/guard2_posterior.csv',2048,'3640bcad4753d24308fd11ef1bdc14ace45f7646c0b655cdd968c0a10a5ce591')]:
  assert sha(C/f)==h
  d=list(csv.DictReader((C/f).open()));assert len(d)==n
  assert all(17.94<float(q['period_d'])<17.96 and float(q['depth_ppm'])>0 for q in d)
 assert len(list(csv.DictReader((C/'training_events.csv').open())))==9
 assert len(list(csv.DictReader((C/'detector_provenance.csv').open())))==187
 print('K2 forecast locks and joint miss verified.',flush=True)
def run(*parts):
 print('Running',*parts,flush=True)
 subprocess.run([sys.executable,'-u',*map(str,parts)],check=True)
def replay():
 Path('tmp').mkdir(exist_ok=True)
 run('verify_212609826.py',SEAL,'--refit','--retrieve')
 run('crossfield_212609826.py')
 run('combined_k2.py')
 run('ephemeris_k2.py')
 run('clock_challenges.py')
 run('detector_get.py')
 run('detector_analysis.py')
 run('fetch_prf.py')
 run('difference_k2.py')
 run('prf_k2.py')
 run('prf_controls.py','--inject')
 run('motion_stress.py')
 run('physical_k2.py')
 run('physical_k2.py','velocity')
 check()
if __name__=='__main__':
 check()
 if sys.argv[1:]==['--reproduce']:replay()
 elif sys.argv[1:]:raise ValueError('Use --reproduce to replay named public K2 sources.')
