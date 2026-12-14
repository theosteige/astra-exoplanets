"""Verify the closed Spectators discovery release or replay it using only the signed inputs."""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys

LOCK='42da547ac75e7abf3a071157f161673ac4a18e448ccaaac1ca9499b9e4b7abf7'
D=Path('design/spectators')
F=Path('findings/spectators')
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def check(manifest):
    for name,h in manifest.items():
        p=Path(name)
        if p.is_absolute()or '..'in p.parts or digest(p)!=h:raise ValueError('Receipt mismatch at '+name)
def stage(script,*args):
    env={**os.environ,**{k:'1'for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')}}
    env['PYTHONPATH']=str((Path('design/interlock/imports')).resolve())+os.pathsep+env.get('PYTHONPATH','')
    subprocess.run([sys.executable,script,*args],check=True,env=env)
def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--reproduce',action='store_true',help='Recompute all signed search products from previously restored discovery inputs.')
    arg.add_argument('--restore',action='store_true',help='Restore SHA-verified public discovery FCOR prefixes and K2SFF only before reproducing.')
    args=arg.parse_args()
    if not __debug__:raise RuntimeError('Assertions required')
    if args.restore and not args.reproduce:arg.error('--restore also requires --reproduce')
    if not (D/'registration.json').is_file():arg.error('Run from the k2 package root')
    if digest(D/'registration.json')!=LOCK:raise ValueError('Unexpected registration')
    original=json.loads((D/'registration.json').read_bytes())['inputs']
    results=json.loads((F/'sha256.json').read_bytes())
    check(original);check(results)
    stage('spectators_freeze.py','--check',LOCK)
    # Reuse the supplied TIME and SAP_QUALITY projections. No standard
    # mission file, new flux product or later campaign is needed here.
    if args.restore:stage('spectators_restore.py','--restore',LOCK)
    if args.reproduce:stage('spectators_run.py',LOCK)
    stage('spectators_decide.py',LOCK)
    stage('spectators_context.py')
    stage('spectators_report.py')
    check(original);check(results)
    print('Verified',len(original),'registered inputs and',len(results),'result files')
    print('Result manifest SHA-256',digest(F/'sha256.json'))
if __name__=='__main__':main()
