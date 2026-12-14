"""Copy exact archive receipts and outcomes after both gates. No external fetch."""
from xr_run import *
from xr_confirm import ALLOC
def package():
    checkspace();dest=Path('xr_bundle');manifest=dest/'xr_manifest.json'
    if manifest.exists():raise ValueError('advanced')
    load(ALLOC,dig(CONF));paths={BASE,CONF,Path('XR_RESULTS.md'),Path('xr_package.py'),Path('xr_replay.py')}
    for doc in (BASE,CONF):paths.update(Path(k)for k in json.loads(doc.read_bytes())['files'])
    for f in (OBS,RESULT):paths.update(x for x in f.iterdir()if x.is_file()and x.suffix in ('.json','.csv','.gz'))
    for f in sorted(paths):
        q=dest/f
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or not q.resolve().is_relative_to(dest.resolve()):raise ValueError('path')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('unportable '+str(f))
        if q.exists()and dig(q)!=dig(f):raise ValueError('mismatched release '+str(f))
        q.parent.mkdir(exist_ok=True,parents=True)
        if not q.exists():shutil.copyfile(f,q)
    checkspace();jwrite(manifest,dict(scope='Discovery rows for HD 164922 and HD 99492, no test measurements.',time_lock=CODE,allocation=ALLOC,confirmation=dig(CONF),files={str(x):dig(dest/x)for x in sorted(paths)}))
    print(dig(manifest),len(paths),sum(f.stat().st_size for f in paths))
if __name__=='__main__':package()
