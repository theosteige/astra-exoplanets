"""Optional offline replay for the illustrative Kepler-560 perturbation test. Requires ttvfast==0.3.0."""
from reproduce import *
def run():
 m=integrity()
 with tempfile.TemporaryDirectory(prefix='binary-560-examples-')as path:
  root=Path(path);stage(root,m)
  for script,names in [('dynamics560.py',['dynamics560.csv','dynamics560_check.csv','dynamics560_rejected.csv','dynamics560.json']),('eccentric560.py',['eccentric560.csv','eccentric560_rejected.csv'])]:
   for name in names:(root/name).unlink()
   env=os.environ.copy()
   for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[k]='1'
   subprocess.run([sys.executable,'-B',script],cwd=root,env=env,check=True)
   for name in names:equate(root,name)
 print('Checked discovery-only synthetic timing examples at the registered data indices.')
if __name__=='__main__':run()
