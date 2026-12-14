"""Offline verification and reproducibility for the registered Ridge survey."""
from pathlib import Path
import os,sys,zipfile,tempfile,shutil,json,hashlib,subprocess,argparse
ROOT=Path(__file__).resolve().parent
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def member(name):
 p=Path(name)
 assert str(p)==name and '..'not in p.parts and not p.is_absolute() and p.suffix not in {'.so','.pyc'}
 return p
def invoke():
 parser=argparse.ArgumentParser()
 g=parser.add_mutually_exclusive_group()
 g.add_argument('--integrity',action='store_true',help='Verify package, roles, both locks, all digests and results. Standard library only.')
 g.add_argument('--cache',type=Path,help='Full replay using all original derived discovery NPZs under this directory.')
 g.add_argument('--public',type=Path,help='Full replay from accepted public discovery products, plus verification of accepted reserve measurements. Provide a writable cache directory.')
 args=parser.parse_args();m=json.loads((ROOT/'ridge_manifest.json').read_text())
 env=os.environ.copy()
 for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[key]='1'
 with tempfile.TemporaryDirectory(prefix='ridge-')as tmp:
  path=Path(tmp)
  for name,h in m['files'].items():
   rel=member(name);p=ROOT/rel
   assert p.stat().st_size==h['bytes']and digest(p)==h['sha256'],name
   if name=='ridge_data.zip':continue
   q=path/rel;q.parent.mkdir(exist_ok=True,parents=True)
   try:os.link(p,q)
   except OSError:shutil.copyfile(p,q)
  with zipfile.ZipFile(ROOT/'ridge_data.zip')as z:
   assert len(z.namelist())==len(set(z.namelist()))==m['members']
   for name in z.namelist():
    v=z.getinfo(name);assert v.file_size<6_000_000
    q=path/member(name);assert not q.exists();q.parent.mkdir(exist_ok=True,parents=True)
    q.write_bytes(z.read(name))
  print('Verified',len(m['files']),'files and unpacked',m['members'],'evidence items',flush=True)
  mode=next((k for k,v in vars(args).items()if v),'compact');x=getattr(args,mode,None)
  rest=[str(x.resolve())]if isinstance(x,Path)else[]
  subprocess.run([sys.executable,'-BS'if args.integrity else'-B','rerun_ridge.py',mode,*rest],cwd=path,env=env,check=True)
if __name__=='__main__':invoke()
