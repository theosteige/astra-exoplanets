"""Bind the prospective RO design and exact identification queries."""
from ro_mock import *
def seal():
    if any(p.exists()for p in (BASE,PILOT,CONF,DATA,RESULT)):raise ValueError('advanced')
    if any(dig(Path('..')/k)!=v for k,v in GUARDS.items()):raise ValueError('external')
    if canonical(positions())!=read(COND/'late.csv'):raise ValueError('guard')
    q=queries()
    files={Path(k)for p in (LOCK,RETRY)for k in json.loads(p.read_bytes())['files']}
    files.update([Path('RO_PLAN.md'),LOCK,RETRY])
    files.update(p for p in RO.rglob('*')if p.is_file()and p.suffix!='.log')
    files.update(Path('.').glob('ro_*.py'))
    for v in list(sys.modules.values()):
        p=getattr(v,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':files.add(Path(p).resolve().relative_to(Path.cwd()))
    for p in files:
        if p.is_symlink()or not p.is_file()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('path '+str(p))
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('unportable '+str(p))
    jwrite(BASE,dict(utc=now(),scope=q,authorization='Only D identities and BJD. New verified seal required to read D science. No R or X access.',files={str(p):dig(p)for p in sorted(files)}))
    verify_base(dig(BASE));print('allocation',dig(BASE),len(files),sum(p.stat().st_size for p in files))
if __name__=='__main__':seal()
