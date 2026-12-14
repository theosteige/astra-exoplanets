"""Assemble a separately relocatable GG release, no change to the registered files."""
from gg_run import *
from gg_retry import FIRST,SECOND,RETRY,NEW,bind
import shutil
def package():
    bind(dig(RETRY))
    files={Path(k)for k in json.loads(ALLOC.read_bytes())['files']}|{Path(k)for k in json.loads(CONF.read_bytes())['files']}|{CONF,Path('gg_package.py'),Path('gg_replay.py'),Path('GG_RESULTS.md')}
    files.update(Path(k) for k in json.loads(RETRY.read_bytes())["files"])
    files.add(RETRY)
    for d in (OBS,NEW,RESULT):files.update(x for x in d.iterdir()if x.is_file()and x.suffix in ('.csv','.json','.gz'))
    root=Path('gg_bundle');m=root/'gg_manifest.json'
    if m.exists():raise ValueError('already sealed')
    for p in sorted(files):
        q=root/p
        if not p.resolve().is_relative_to(Path.cwd())or p.is_symlink()or not q.resolve().is_relative_to(root.resolve()):raise ValueError('local')
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('unportable '+str(p))
        if q.exists()and dig(p)!=dig(q):raise ValueError('old copy')
        q.parent.mkdir(exist_ok=True,parents=True)
        if not q.exists():shutil.copyfile(p,q)
    jwrite(m,dict(scope='GJ 649 D and on-star controls only. All R remain closed.',time_lock=CODE,amendment=CODE2,allocation=FIRST,confirmation=dig(CONF),retry=dig(RETRY),files={str(p):dig(root/p)for p in sorted(files)}))
    print('manifest',dig(m),len(files),sum(p.stat().st_size for p in files))
if __name__=='__main__':package()
