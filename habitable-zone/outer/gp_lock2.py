"""Freeze GP D models, exact selectors, all guards and signed preliminary tests."""
from gp_run import *
import gp_rehearsal,gp_power
def make():
    if any(x.exists()for x in (OBS,RESULT,ALLOC)):raise ValueError('prior science')
    q=plan()
    if any(dig(Path('..')/k)!=v for k,v in GUARDS.items()):raise ValueError('external registry')
    for f in json.loads((G/'provenance.json').read_bytes())['roles']:
        if dig(Path(f['source']))!=f['sha256']:raise ValueError('earlier role changed')
    files={Path(k)for k in json.loads(LOCK.read_bytes())['files']}
    files.update([Path('GP_PLAN.md'),Path('g687/nightly.csv.gz'),CONTROL])
    files.update(f for f in G.rglob('*')if f.is_file()and f.suffix!='.log')
    files.update(Path('.').glob('gp_*.py'))
    for mod in list(sys.modules.values()):
        p=getattr(mod,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':files.add(Path(p).resolve().relative_to(Path.cwd()))
    for f in files:
        if f.is_symlink()or not f.is_file()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('bad path')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('identity '+str(f))
    jwrite(ALLOC,dict(utc=now(),protection='GP discovery only, 195 exact projections in the existing local optical tables. GAPS HARPS-N, late CLS, SPIRou and late HARPS science closed.',selection=q,files={str(f):dig(f)for f in sorted(files)}))
    confirm(dig(ALLOC));print('LOCK',dig(ALLOC),len(files),sum(f.stat().st_size for f in files))
if __name__=='__main__':make()
