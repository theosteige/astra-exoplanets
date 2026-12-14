"""Produce the evidence directory, excluding any raw FITS or compressed measurement arrays."""
from xg_replay import *
def package():
    inv=audit()
    paths={AL,Path('XG_RESULTS.md'),Path('xg_package.py'),Path('xg_replay.py'),Path('xg_public.log'),RECORD}
    if not Path('xg_public.log').read_text().endswith('Public re-download.\n'):raise ValueError('incomplete public replay')
    paths.update(Path(k)for k in inv)
    paths.update(Path(k)for k in json.loads(AL.read_bytes())['files'])
    paths.update((Y/'supplement').glob('*'))
    stage=Path('xg_release');outputs={}
    for t in sorted(paths):
        if t.suffix in ('.npz','.fits')or t.is_symlink()or not t.resolve().is_relative_to(Path.cwd()):raise ValueError('out-of-scope '+str(t))
        if t.suffix!='.gz' and (b'/Use'+b'rs/')in t.read_bytes():raise ValueError('personal path '+str(t))
        p=stage/t;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(t,p)
        if dig(p)!=dig(t):raise ValueError('copy')
        outputs[str(t)]=dig(p)
    m=stage/'xg_manifest.json'
    jwrite(m,dict(registration=CODE,files=outputs))
    print('Staged',len(outputs),dig(m),sum(x.stat().st_size for x in paths))
if __name__=='__main__':package()
