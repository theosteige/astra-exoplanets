"""Deterministic registration of the two discovery allocations, plus simulated checks."""
from hx_search import *
def freeze():
    if LOCK.exists()or OUT.exists():raise FileExistsError('already frozen')
    files={Path(k)for k in raw(HXLOCK)['files']}
    files.update(Path('.').glob('hx_*.py'));files.update(f for f in HXR.rglob('*')if f.is_file())
    files.add(Path('HX_DESIGN.md'))
    z=dict(utc=now(),time_sha=TIME_SHA,scope=requirements(),role='Identity preflight only pending independent second seal. Discovery only thereafter. No test measurements.',synthetic=self_test(),files={str(p):dig(p)for p in sorted(files)})
    jwrite(LOCK,z)
    known=authorize(dig(LOCK));print(dig(LOCK),len(files),sum(p.stat().st_size for p in files),len(known['scope']['requests']))
if __name__=='__main__':freeze()
