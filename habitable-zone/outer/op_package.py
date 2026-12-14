"""Build an immutable independent, relocatable analysis from the two discovery seals."""
from op_confirm import *
import shutil
def pack(second):
    q=authorized(FIRST,second)
    for x in q['new_D']:proof(x,FIRST,second)
    paths={Path(k)for k in json.loads(ALLOC.read_bytes())['files']}|{Path(k)for k in json.loads(CONF.read_bytes())['files']}|{CONF,Path('op_package.py'),Path('op_replay.py'),Path('OP_RESULTS.md')}
    for d in (OBS,RESULT):paths.update(f for f in d.iterdir()if f.is_file()and f.suffix in ('.csv','.json','.gz'))
    root=Path('op_release');dest=root/'op_manifest.json'
    if dest.exists():raise ValueError('immutable')
    for f in sorted(paths):
        h=root/f
        if not f.is_file()or f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or not h.resolve().is_relative_to(root.resolve()):raise ValueError('file')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('path '+str(f))
        if h.exists()and dig(h)!=dig(f):raise ValueError('prior '+str(f))
        h.parent.mkdir(exist_ok=True,parents=True)
        if not h.exists():shutil.copyfile(f,h)
    jwrite(dest,dict(scope='GJ 411 optical discovery only and historical controls. No R measurements.',allocation=FIRST,timing=CODE,release=second,files={str(f):dig(root/f)for f in sorted(paths)}))
    print('BUNDLE',len(paths),sum(p.stat().st_size for p in paths),dig(dest))
if __name__=='__main__':pack(sys.argv[1])
