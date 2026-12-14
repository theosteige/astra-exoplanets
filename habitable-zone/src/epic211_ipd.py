"""Inspect Gaia DR4 image parameter determination (IPD) data for the registered test."""
from epic211_al import *
import h5py
def export(s=GID):
    pre()
    # Bhumi is a third-party display and local mirror. Never depend on
    # proprietary data or request a user credential. SSA archive source_id.
    url='https://bhumi.flatironinstitute.org/dr4/api/download/'+str(s)
    raw=WORK/'bhumi'/(str(s)+'.h5')
    m=raw.with_suffix('.json')
    if not raw.is_file():
        start=now()
        res=requests.get(url,timeout=(10,90))
        res.raise_for_status()
        assert res.content[:8]==b'\x89HDF\r\n\x1a\n'
        put(raw,res.content)
        put(m,emit(dict(url=url,utc=start,source_id=str(s),bytes=len(res.content),registration=sha(OUT/'registration.md'),sha256=sha(raw))))
    q=json.loads(m.read_bytes())
    assert sha(raw)==q['sha256'] and str(s)==q['source_id'] and q['registration']==sha(OUT/'registration.md')
    return raw
if __name__=='__main__':
    p=export()
    with h5py.File(p,'r')as h:
        print(p.stat().st_size,list(h))
        def show(n,x):
            if 'epoch_astrometry'in n and n.count('/')==1:print(n,str(x.dtype)[:1600]if hasattr(x,'dtype') else list(x)[:60])
        h.visititems(show)
