"""Replay the known-host K2 search using the archived inputs and immutable split."""
import os,subprocess,sys,json
from pathlib import Path
from hashlib import sha256
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
def run(*args):
 print('Running',*args,flush=True)
 subprocess.run([sys.executable,'-u',*args],check=True)
def replay():
 # Archived source catalogs and guard reports are the default. Catalog query
 # results can change, and a changed source list must not redefine the sample.
 for name in ['plan','fetch','timing','resonance','search','single','localize','challenge','posterior','test','trials']:
  run('optics_'+name+'.py')
 run('optics_aliases.py','prepare')
def main():
 if not __debug__:raise ValueError('assertions are required')
 cmd=sys.argv[1]if len(sys.argv)>1 else'discovery'
 if cmd=='discovery':replay()
 elif cmd=='catalogs':
  # Optional, checks original public metadata only when snapshots are local.
  from optics_analogs import read,choose
  for k,v in json.loads(Path('design/split.json').read_bytes())['sources'].items():
   if k in ('k2ticxmatch_20210831.csv.gz','nasa_k2.csv','k2pandc.csv'):
    assert sha256(Path('archive',k).read_bytes()).hexdigest()==v['sha256']
  choose(read())
 elif cmd=='check':
  from optics_register import authorized
  q=authorized(sys.argv[2]);print('Verified',len(q['inputs']),'files')
 elif cmd=='recovery':run('optics_blind.py',sys.argv[2])
 elif cmd=='aliases':run('optics_aliases.py','aliases',sys.argv[2])
 else:raise ValueError('unknown stage')
if __name__=='__main__':main()
