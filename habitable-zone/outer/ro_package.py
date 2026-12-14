"""Assemble the portable discovery bundle after verifying the original seals."""
from ro_run import *
from ro_confirm import SCOPE
def package():
    load(SCOPE,dig(CONF))
    files={Path(k)for p in (BASE,CONF)for k in json.loads(p.read_bytes())['files']}|{BASE,CONF,Path('ro_package.py'),Path('ro_replay.py'),Path('RO_RESULTS.md')}
    for d in (DATA,RESULT):files.update(x for x in d.iterdir()if x.is_file()and x.suffix in ('.csv','.json','.gz'))
    root=Path('ro_bundle');m=root/'ro_manifest.json'
    if m.exists():raise ValueError('already sealed')
    for p in sorted(files):
        q=root/p
        if not p.resolve().is_relative_to(Path.cwd())or p.is_symlink()or not q.resolve().is_relative_to(root.resolve()):raise ValueError('local')
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('unportable '+str(p))
        if q.exists()and dig(p)!=dig(q):raise ValueError('old copy')
        q.parent.mkdir(exist_ok=True,parents=True)
        if not q.exists():shutil.copyfile(p,q)
    jwrite(m,dict(scope='HD 176986 and GJ 328 D only. All R and X remain closed.',time_lock=TLOCK,amendment=T2,allocation=SCOPE,confirmation=dig(CONF),files={str(p):dig(root/p)for p in sorted(files)}))
    print('manifest',dig(m),len(files),sum(p.stat().st_size for p in files))
if __name__=='__main__':package()
