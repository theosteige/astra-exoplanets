"""Bind static metadata, the single-event null, all original locks, compact D data and offline replay."""
from tr_rotator import *
import shutil
def bundle():
    if len(validate(MEAS))!=9 or sum(len(x)for _,x in authenticated_keys(MEAS))!=57056:raise ValueError('inputs')
    if not Path('tr_replay.log').read_text().endswith('Offline.\n')or not Path('redcounts/replay.log').read_text().endswith('series used.\n'):raise ValueError('verification')
    paths={TS,DLOCK,AMEND,ALT}
    for seal in [TS,DLOCK,AMEND,ALT]:paths.update(Path(z)for z in json.loads(seal.read_bytes())['files'])
    for root in [R,Path('redcounts')]:
        paths.update(f for f in root.rglob('*')if f.is_file()and f.suffix in ('.json','.csv','.gz','.log'))
    for pat in ['gx_*.py','tr_*.py','zx_*.py','TR*.md','GX.md','ZX.md','tr_replay.log']:paths.update(Path('.').glob(pat))
    stage=Path('tr_release');hashes={}
    for p in sorted(paths):
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('path '+str(p))
        if p.suffix in ('.log','.py','.json','.md')and (b'/Use'+b'rs/')in p.read_bytes():raise ValueError('nonportable '+str(p))
        dst=stage/p;dst.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,dst)
        if dig(dst)!=dig(p):raise ValueError('copy')
        hashes[str(p)]=dig(dst)
    meta=stage/'tr_manifest.json'
    jwrite(meta,dict(role='TRAPPIST-South provisional ground screen, Gaia/ESO & ZTF counts only. No triggers. No TESS series.',time=TIME_SHA,allocation=DS,alternate=MEAS,files=hashes))
    print(dig(meta),len(hashes),sum(p.stat().st_size for p in paths))
if __name__=='__main__':bundle()
