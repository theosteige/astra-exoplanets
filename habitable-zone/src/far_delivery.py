"""Follow a single MAST 303 to the public bucket with the existing resolver."""
import sys
from unittest.mock import patch
from pathlib import Path
import frontier_staged as stage
import far_release as r
REC=r.HERE/'transport.json'
def register(h):
    jobs=r.verify(h)
    assert not REC.exists() and not list(r.CACHE.rglob('*.npz')) and not list(r.CACHE.rglob('*.json'))
    a=[]
    for job in jobs[:4]:
        x,=r.read(r.cache(job).with_suffix('.error'))
        assert x['job']==job and x['lock']==h and x['error']=='OSError: HTTP 303' and 'retrieved' not in x
        a.append(x)
    r.write(REC,dict(utc=r.utc(),binding=h,original=a,driver=r.hashf(__file__),adapter=r.hashf(stage.__file__),
        reason='The first four requests returned 303 only. Reuse the Frontier staging resolver restricted to one public MAST HTTPS staged ZIP. Leave forecasts, scoring, allocation, timing, quality and coverage unchanged.'))
    print(r.hashf(REC))
def run(h,b,n='276'):
    assert b==r.hashf(REC)
    z=r.read(REC)
    assert z['binding']==h and z['driver']==r.hashf(__file__) and z['adapter']==r.hashf(stage.__file__)
    stage.install()
    with patch.object(r.prev,'FIELDS',r.FIELDS):r.acquire(h,int(n))
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    {'register':register,'fetch':run}[sys.argv[1]](*sys.argv[2:])

