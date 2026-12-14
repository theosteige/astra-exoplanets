"""Copy the metadata-only release. Existing manifests and files are never replaced."""
from dp_static import *
import lzma
def pack():
    dest=Path('dp_bundle');m=dest/'dp_manifest.json'
    if m.exists() or shutil.disk_usage('.').free<10*1024**3+32*1024**2:raise ValueError('guard')
    paths=[*Path('.').glob('dp*.py'),Path('co_query.py'),Path('nv_base.py'),Path('DP_AUDIT.md'),*(f for f in DP.rglob('*')if f.is_file())]
    for p in sorted(paths):
        q=dest/p
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or not q.resolve().is_relative_to(dest.resolve()):raise ValueError('path')
        data=p.read_bytes()
        if p.suffix=='.gz':data=gzip.decompress(data)
        if p.suffix=='.xz'and p.name!='gcns64.xz':data=lzma.decompress(data)
        if p.name!='gcns64.xz'and(b'/Us'+b'ers/'in data or b'AccessKe'+b'yId='in data or b'Bea'+b'rer 'in data):raise ValueError('unportable '+str(p))
        q.parent.mkdir(parents=True,exist_ok=True)
        if q.exists()and dig(q)!=dig(p):raise ValueError('changed '+str(p))
        if not q.exists():
            if p.suffix=='.xz':os.link(p,q)
            else:shutil.copyfile(p,q)
    jwrite(m,dict(scope='Discovery period digests, metadata-only archive feasibility and precision audit. No epoch measurements.',routes=51,stars=34,records=188310,guard='dpairs/sky/resolved.csv',files={str(x):dig(dest/x)for x in sorted(paths)}))
    print('ARCHIVE',len(paths),sum(x.stat().st_size for x in paths),dig(m),flush=True)
if __name__=='__main__':pack()
