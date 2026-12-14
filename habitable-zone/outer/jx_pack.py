"""Bind supplementary diagnostics to the existing JR archive without duplicating it."""
from pathlib import Path
import hashlib,json,shutil
def dig(p):return hashlib.sha256(p.read_bytes()).hexdigest()
dest=Path('jx_release');src=Path('jr_release/jr_manifest.json')
manifest=dest/'jx_manifest.json'
if manifest.exists():raise ValueError('locked')
files=[Path(p)for p in ['JX.md','jx_diag.py','jx_window.py','jx_rotate.py','jx_replay.py','jx_pack.py']]
files.extend(f for f in sorted(Path('jrdiag').glob('*.csv'))if f.name!='groups.csv')
for f in files:
    dst=dest/f;dst.parent.mkdir(exist_ok=True,parents=True)
    if dst.exists()and dig(f)!=dig(dst):raise ValueError('prior file '+str(f))
    if not dst.exists():shutil.copyfile(f,dst)
v=dict(earlier=dig(src),scope='post-selection diagnostics on JR D, earlier APERO D, no additional exposure',files={str(k):dig(dest/k)for k in files})
manifest.write_text(json.dumps(v,sort_keys=True,indent=2)+'\n')
print(len(files),dig(manifest))
