"""Portable sealed evidence. No credentials, no raw exposures, no external paths."""
from dt_search import *
import shutil
def bundle(code):
    opened(code);files={Path(k)for k in json.loads(ALLOC.read_bytes())['files']}|{ALLOC,Path('dt_replay.py'),Path('dt_package.py'),Path('DT_RESULTS.md')}
    for d in (SCI,RESULT):files.update(f for f in d.iterdir()if f.is_file()and f.suffix in ('.csv','.json','.gz'))
    root=Path('dt_release');dest=root/'dt_manifest.json'
    if dest.exists():raise ValueError('immutable')
    for f in sorted(files):
        h=root/f
        if not f.is_file()or f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or not h.resolve().is_relative_to(root.resolve()):raise ValueError('file')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('path '+str(f))
        if h.exists()and dig(h)!=dig(f):raise ValueError('prior '+str(f))
        h.parent.mkdir(exist_ok=True,parents=True)
        if not h.exists():shutil.copyfile(f,h)
    jwrite(dest,dict(scope='Gl 445 optical discovery only and earlier positive controls. No CFHT measurements of Gl 445 or TOI-2120.',code=code,timing=CODE,files={str(p):dig(root/p)for p in sorted(files)}))
    print('BUNDLE',len(files),sum(p.stat().st_size for p in files),dig(dest))
if __name__=='__main__':bundle(sys.argv[1])
