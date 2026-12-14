"""Bind the original manifest and RO overlap mask, preserving all byte contents."""
from nv_base import *
from xr_archive import original,calendar
import shutil
base=Path('xr_bundle');p=Path('ropes/conditional/calendar.csv');q=Path('xr_archive.py')
if (base/'xr_addendum.json').exists():raise ValueError('sealed')
assert dig(p)==dig(Path('ro_bundle')/p)==json.loads(Path('ro_bundle/ro_manifest.json').read_bytes())['files'][str(p)]==calendar
assert dig(base/'xr_manifest.json')==original
files={s:dig(base/s)for s in ['xr_manifest.json']}
for f in [p,q,Path('xr_add.py')]:
    (base/f).parent.mkdir(exist_ok=True,parents=True)
    if not (base/f).exists():shutil.copyfile(f,base/f)
    assert dig(base/f)==dig(f)
    files[str(f)]=dig(f)
jwrite(base/'xr_addendum.json',dict(files=files,ro_manifest=dig(Path('ro_bundle/ro_manifest.json')),scope='First detached replay lacked the existing RO GJ 328 reserve calendar when reconstructing other-star same-instrument masks. The exact chronology-only file is unchanged from the earlier RO release. No new data, filters, measurements or outcome edits. Use python -B xr_archive.py --full for all checks or --local for the discovery analysis.'))
print(dig(base/'xr_addendum.json'),len(files))
