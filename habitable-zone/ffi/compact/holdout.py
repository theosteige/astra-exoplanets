"""Recovery tests at predeclared epochs. Phase scores are relative controls."""
from refine import *
from freeze import digest
H=Path('heldout')
def rawflux(g,s,spatial=.85):
    f=H/f'{g}_s{s:03d}.npz';meta=json.loads(f.with_suffix('.json').read_text())
    assert digest(f)==meta['extracted_sha256'] and digest(f'predictions/{g}.json')==meta['frozen']
    with np.load(f)as a:
        t,x,y,fl,flag,dt=[a[v]for v in ('t','x','y','flux','quality','dt')]
    ok=(flag==0)&np.isfinite(t)&np.isfinite(fl).all(axis=(1,2))
    t=t[ok];fl=fl[ok].astype(float)
    ii,jj=np.indices(fl.shape[1:]);r=np.hypot(jj-x,ii-y)
    w=np.exp(-.5*(r/spatial)**2)*(r<=2.6)
    sky=np.median(fl[:,r>=3.6],axis=1)
    vec=np.einsum('ijk,jk->i',fl,w)-sky*w.sum()
    norm=np.median(vec)
    if norm<=0:raise ValueError('nonpositive baseline')
    flux=1-vec/norm
    sig=sigstep(flux)
    return s,t,flux,float(dt),float(sig)
