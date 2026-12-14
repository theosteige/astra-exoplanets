"""Preserve literal catalog rows used by the static scene checks. No visits or FITS."""
from pathlib import Path
import sys,json,hashlib,zipfile,shutil
BASE=Path(__file__).resolve().parent
NAMES=['cones3.json','field.csv','field_guard.csv','proj.csv','sample_field.csv']
def digest(value):return hashlib.sha256(value).hexdigest()
def pack(root):
 from static_margin import limit
 limit()
 idx={}
 with zipfile.ZipFile(root/'fieldpack.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as f:
  for k in NAMES:
   b=(root/k).read_bytes();idx[k]=dict(bytes=len(b),sha256=digest(b))
   f.writestr(k,b)
 with (root/'fieldpack.json').open('x')as a:print(json.dumps(idx,indent=1),file=a)
def check(root,dest=None):
 idx=json.loads((root/'fieldpack.json').read_text())
 if dest:
  assert dest.is_dir()and not any(dest.iterdir()) and shutil.disk_usage(dest).free>10.5*2**30
 with zipfile.ZipFile(root/'fieldpack.zip')as f:
  assert list(idx)==f.namelist()==NAMES
  for k,v in idx.items():
   b=f.read(k);assert v['bytes']==len(b)and digest(b)==v['sha256']
   if (root/k).exists():assert digest((root/k).read_bytes())==v['sha256']
   if dest:
    with (dest/k).open('xb')as p:p.write(b)
 return sum(v['bytes']for v in idx.values())
if __name__=='__main__':
 assert __debug__
 if sys.argv[1:]==['pack']:pack(BASE)
 elif sys.argv[1:]:assert len(sys.argv)==3 and sys.argv[1]=='unpack'
 print('catalog bytes',check(BASE,Path(sys.argv[2])if len(sys.argv)==3 else None))
