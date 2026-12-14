"""Assemble a portable preflight and discovery plan. Does not touch any science product."""
from nd_release import *
def freeze():
    if ALLOC.exists()or OBS.exists()or PRE.exists():raise ValueError('already allocated')
    import nd_example,nd_strict,nd_confirm,nd_run,nd_veto
    q=plan()
    files={Path(k)for k in verify(CODE)['files']}
    files.update(Path('.').glob('nd_*.py'))
    files.update(f for f in ND.rglob('*')if f.is_file()and not f.name.startswith('.'))
    files.add(Path('ND_PLAN.md'))
    if len(read(PLAN/'demo.csv'))!=4 or len(read(PLAN/'controls.csv'))!=54:raise ValueError('design')
    for f in files:
        if not f.is_file()or f.is_symlink()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('scope')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('path '+str(f))
    jwrite(ALLOC,dict(utc=now(),timing=CODE,scope='Discovery registration. Metadata preflight first, second lock mandatory before measurement. All reserve measurements remain closed.',allowed=q,files={str(f):dig(f)for f in sorted(files)}))
    print('PASS',dig(ALLOC),len(files),sum(f.stat().st_size for f in files))
if __name__=='__main__':freeze()
