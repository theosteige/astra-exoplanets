"""Reproduce the second EVEREST and GCNS scans and verify the registered test."""
from pathlib import Path
import sys,os,subprocess
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS'):os.environ[key]='1'
os.chdir(Path(__file__).resolve().parent)
TEST='64736b79f3f3aecd0fd300212a749973fd2d15d95610658e6393db37e603c705'

def run(*cmd):
 print('Running',*cmd,flush=True)
 subprocess.run([sys.executable,'-u',*cmd],check=True)
def main(args):
 if not args:args=['check']
 Path('tmp').mkdir(exist_ok=True)
 for stage in args:
  if stage=='check':
   run('continuation_plan.py');run('nearby_plan.py')
   import continuation_fetch,nearby_fetch
   a=continuation_fetch.roster();b=nearby_fetch.roster()
   if set(a)&set(b):raise ValueError('overlap')
   print('Sealed extension rosters verified',len(a),len(b),flush=True)
   run('verify_211716629.py',TEST)
  elif stage=='everest2':
   run('continuation_fetch.py')
   run('continuation_search.py',stage)
   run('repeat_diagnostics.py')
  elif stage=='nearby':
   run('nearby_fetch.py')
   run('continuation_search.py',stage)
   for task in ('countersearch','compare_plan','compare','motion','pixels_fetch','apertures'):
    run(f'nearby_{task}.py')
  elif stage=='test':
   run('verify_211716629.py',TEST,'--refit','--retrieve')
  elif stage=='all':main(['check','everest2','nearby','test'])
  else:raise ValueError(stage)
if __name__=='__main__':main(sys.argv[1:])
