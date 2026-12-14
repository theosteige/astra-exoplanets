"""Assemble a separately relocatable GP release, no change to the registered files."""
from gp_run import *
import shutil
AUTH='9322630f54fa3a268df2ef24dd73c1e22873b716105be6f6610f3e868fd20645'
def package():
    load(AUTH)
    files={Path(k)for k in json.loads(ALLOC.read_bytes())['files']}|{ALLOC,Path('gp_package.py'),Path('gp_replay.py'),Path('GP_RESULTS.md')}
    for d in (OBS,RESULT):files.update(x for x in d.iterdir()if x.is_file()and x.suffix in ('.csv','.json','.gz'))
    root=Path('gp_bundle');m=root/'gp_manifest.json'
    if m.exists():raise ValueError('already sealed')
    for p in sorted(files):
        q=root/p
        if not p.resolve().is_relative_to(Path.cwd())or p.is_symlink()or not q.resolve().is_relative_to(root.resolve()):raise ValueError('local')
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('unportable '+str(p))
        if q.exists()and dig(p)!=dig(q):raise ValueError('old copy')
        q.parent.mkdir(exist_ok=True,parents=True)
        if not q.exists():shutil.copyfile(p,q)
    jwrite(m,dict(scope='GJ 849 D and earlier historical controls only. All R remain closed.',time_lock=CODE,allocation=AUTH,files={str(p):dig(root/p)for p in sorted(files)}))
    print('manifest',dig(m),len(files),sum(p.stat().st_size for p in files))
if __name__=='__main__':package()
