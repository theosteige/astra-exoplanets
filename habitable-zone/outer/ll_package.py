"""Build a portable receipt-and-public-replay package. Never stage time-series arrays."""
import shutil
from ll_replay import *

def bundle():
    if len(audit())!=17:raise ValueError('inventory')
    log=Path('ll_public.log')
    if not log.read_text().endswith('Fresh public copies verified.\n'):raise ValueError('replay')
    readme=Path('LL_RESULTS.md')
    paths={AL,Path('ll_package.py'),Path('ll_replay.py'),readme,L/'integrity.json',log}
    paths.update(Path(z)for z in json.loads(AL.read_bytes())['files'])
    paths.update(Path(z)for z in audit())
    root=Path('ll_release');hashes={}
    for src in sorted(paths):
        if src.suffix in ('.npz','.fits')or src.is_symlink()or not src.resolve().is_relative_to(Path.cwd()):raise ValueError('path')
        if src.suffix!='.gz'and b'/Use'+b'rs/'in src.read_bytes():raise ValueError('personal path')
        dst=root/src
        dst.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(src,dst)
        if dig(src)!=dig(dst):raise ValueError('copy')
        hashes[str(src)]=dig(dst)
    m=root/'ll_manifest.json'
    jwrite(m,dict(role='LHS 3154 D and real control, no trigger. 51 and 78 closed.',allocation=CODE,files=hashes))
    print(dig(m),len(hashes),sum(t.stat().st_size for t in paths))
if __name__=='__main__':bundle()
