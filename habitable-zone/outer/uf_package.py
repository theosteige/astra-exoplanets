"""Small portability stage of the guarded survey, discovery receipts, controls and analysis."""
from uf_replay import *
import shutil
def package():
    inv=audit()
    if len(inv)!=33:raise ValueError('receipt count')
    paths={LOCK,Path('UF_RESULTS.md'),Path('uf_package.py'),Path('uf_replay.py'),Path('uf_public.log'),Q/'integrity.json'}
    if not Path('uf_public.log').read_text().endswith('Public re-download.\n'):raise ValueError('public replay')
    paths.update(Path(k)for k in inv)
    paths.update(Path(k)for k in json.loads(LOCK.read_bytes())['files'])
    stage=Path('uf_release');outputs={}
    for t in sorted(paths):
        if t.suffix in ('.npz','.fits')or t.is_symlink()or not t.resolve().is_relative_to(Path.cwd()):raise ValueError('out-of-scope file '+str(t))
        if t.suffix!='.gz' and (b'/Use'+b'rs/')in t.read_bytes():raise ValueError('local path '+str(t))
        p=stage/t;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(t,p)
        if dig(p)!=dig(t):raise ValueError('copy')
        outputs[str(t)]=dig(p)
    m=stage/'uf_manifest.json'
    jwrite(m,dict(role='Ten faint TGLC stars. Failed full calibration and zero qualified dips. No reserve access.',allocation=CODE,files=outputs))
    print(dig(m),len(outputs),sum(t.stat().st_size for t in paths))
if __name__=='__main__':package()
