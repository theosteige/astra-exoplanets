"""Verify the manifest and replay only authorized observations in a temporary directory."""
import argparse,hashlib,json,os,shutil,subprocess,sys,tempfile,zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def safe(name):
 p=Path(name)
 assert not p.is_absolute() and '..'not in p.parts and str(p)==name and not p.name.endswith(('.so','.pyc'))
 return p
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def unpack(temp):
 mapping=json.loads((ROOT/'manifest.json').read_text())
 for name,item in mapping['files'].items():
  src=ROOT/safe(name)
  assert src.stat().st_size==item['bytes']and digest(src)==item['sha256'],name
  if name!='replay_data.zip':
   dest=temp/name;dest.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(src,dest)
 with zipfile.ZipFile(ROOT/'replay_data.zip')as z:
  assert len(z.namelist())==len(set(z.namelist()))==mapping['zip_members']
  for n in z.namelist():
   dest=temp/safe(n)
   assert not dest.exists() and z.getinfo(n).file_size<12*2**20
   dest.parent.mkdir(exist_ok=True,parents=True);dest.write_bytes(z.read(n))
 print('Verified',len(mapping['files']),'manifest files and',mapping['zip_members'],'compressed records',flush=True)
def main():
 if not __debug__:raise RuntimeError('Use Python without -O')
 a=argparse.ArgumentParser(description=__doc__)
 g=a.add_mutually_exclusive_group()
 g.add_argument('--cache',type=Path,help='Full local replay from an existing NGTS work directory with reduced, corrected, test8/native')
 g.add_argument('--redownload',type=Path,help='Retrieve exactly 182 accepted ground series and the five registered TESS sectors into this writable cache, verify, and replay')
 g.add_argument('--spot',type=Path,help='Refresh only the two reviewed science rows from ESO into this cache, then run compact replay')
 g.add_argument('--integrity',action='store_true',help='Standard-library-only manifest, three registrations, receipts and totals checks')
 args=a.parse_args()
 with tempfile.TemporaryDirectory(prefix='ngts-public-')as tmp:
  temp=Path(tmp);unpack(temp)
  env=os.environ.copy()
  for n in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:env[n]='1'
  mode=next((k for k,v in vars(args).items()if v),'compact')
  path=getattr(args,mode,None)
  more=[str(path.resolve())]if isinstance(path,Path)else[]
  subprocess.run([sys.executable,'-B',str(temp/'rerun.py'),mode,*more],cwd=temp,env=env,check=True)
if __name__=='__main__':main()
