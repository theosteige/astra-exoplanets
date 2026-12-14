"""Optional replay of the postselection timing examples. Requires ttvfast==0.3.0."""
from reproduce import *
def run():
 m=integrity()
 with tempfile.TemporaryDirectory(prefix='kepler-wide-ttv-')as path:
  root=Path(path);stage(root,m)
  names=['synthetic_orbits.csv','synthetic_checks.csv','synthetic_report.json']
  for name in names:(root/name).unlink()
  env=os.environ.copy()
  for n in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[n]='1'
  subprocess.run([sys.executable,'-B','synthetic_orbits.py'],cwd=root,env=env,check=True)
  for name in names:equate(root,name)
 print('Reproduced all 512 synthetic timing scenarios and 48 finer-step checks.')
if __name__=='__main__':run()
