"""Construct an explicit portable static and source manifest before accessing any D measurements."""
from freeze import *
from fieldpack import NAMES
from static_margin import limit
def collect(root):
 assert not any((root/n).exists()for n in ['materials.json','release.json','derived','tests','results','scan','forecast','allocation.json'])
 omit=set(NAMES)|{'tic.log','collect.log'}
 names={f.name for f in root.iterdir()if f.is_file()and f.name not in omit}
 names.update(str(f.relative_to(root))for f in (root/'spatial').rglob('*')if f.is_file()and '__pycache__'not in f.parts)
 assert all((root/n).stat().st_size and b'/'+b'Users/'not in (root/n).read_bytes()for n in names)
 assert not any(Path(n).suffix in ('.fits','.npz','.npy','.pyc','.dylib','.so') for n in names)
 for n in sorted(names):
  if n.endswith('.py'):compile((root/n).read_text(),n,'exec')
 return sorted(names)
if __name__=='__main__':
 limit();names=collect(D)
 print('prospective materials',len(names),sum((D/n).stat().st_size for n in names))
 if sys.argv[1:]==['seal']:
  print('checked',validate(D))
  save(D/'materials.json',names)
  seal()
  print('Verified',verify(),len(members(D)),load(D/'allocation.json')['counts'])
