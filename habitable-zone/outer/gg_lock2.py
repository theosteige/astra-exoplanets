"""Freeze a new internal design, after the original calendar-only feasibility failure."""
from gg_run import *
import gg_synthetic
def freeze():
    if any(x.exists()for x in (ALLOC,PRE,CONF,OBS,RESULT)):raise ValueError('advanced')
    q=request()
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('other protocols')
    p=json.loads(LOCK.read_bytes())
    files={Path(k)for k in p['files']}|{Path(k)for k in json.loads(AMEND.read_bytes())['files']}
    files.add(Path('GG_PLAN.md'))
    files.update(f for f in U.rglob('*')if f.is_file()and f.suffix!='.log')
    files.update(Path('.').glob('gg_*.py'))
    for m in list(sys.modules.values()):
        p=getattr(m,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':files.add(Path(p).resolve().relative_to(Path.cwd()))
    for f in files:
        if f.is_symlink()or not f.is_file()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('file '+str(f))
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('path '+str(f))
    jwrite(ALLOC,dict(utc=now(),authorization='Identifier/date preflight only for 34 early Keck, 55 prior VIS and 86 HN D sequences. No science until a second, verified preflight receipt. All 57 HN test, 46 later Keck and every unallocated measurement and every other star remain closed.',scope=q,files={str(f):dig(f)for f in sorted(files)}))
    verify_plan(dig(ALLOC));print(dig(ALLOC),len(files),sum(f.stat().st_size for f in files))
if __name__=='__main__':freeze()
