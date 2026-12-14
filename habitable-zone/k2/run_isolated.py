"""Reproduce the isolated-event search without accessing any reserved exposure."""
import os,subprocess,sys,json
from pathlib import Path
from hashlib import sha256
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
def run(*args):
 print('Running',*args,flush=True)
 subprocess.run([sys.executable,'-u',*args],check=True)
def replay():
 for name in ['scan','controls','rank','plan','checks','results']:run('isolated_'+name+'.py')
 for name in ['plan','localize','challenge','ensemble','prior','test','trials','coverage']:run('single588_'+name+'.py')
 run('single588_aliases.py','prepare')
def main():
 if not __debug__:raise ValueError('assertions are required')
 cmd=sys.argv[1]if len(sys.argv)>1 else'discovery'
 if cmd=='discovery':replay()
 elif cmd=='catalogs':
  from single588_analogs import read,choose
  for k,v in json.loads(Path('design/split.json').read_bytes())['sources'].items():
   if k in ('k2ticxmatch_20210831.csv.gz','nasa_k2.csv','k2pandc.csv'):
    assert sha256(Path('archive',k).read_bytes()).hexdigest()==v['sha256']
  choose(read())
 elif cmd=='check':
  from single588_register import authorized
  q=authorized(sys.argv[2]);print('Verified',len(q['inputs']),'files')
 elif cmd=='recovery':run('single588_blind.py',sys.argv[2])
 elif cmd=='aliases':run('single588_aliases.py','aliases',sys.argv[2])
 else:raise ValueError('unknown stage')
if __name__=='__main__':main()
