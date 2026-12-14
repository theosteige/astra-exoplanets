"""Synthetic timing, coverage and sign verification, independent of the data."""
from types import SimpleNamespace as NS
import numpy as np
from relay_kernel import CAD,TESS,prepare,template,rank,stress,alias_grid,phase
from relay_plan import PLAN,save


def execute():
    r=NS(r=.31,mass=.28,prv=15.,prg=22.,pem=64.,lum=.0088,blend=.006)
    p=22.81732;e=2395.8123;d=.106
    anchor=e+np.rint((4750.-e)/p)*p
    rng=np.random.default_rng(55806)
    series=[]
    for start,stop,dt,sigma in [(2387.,2463.,CAD,330.),(anchor-11.,anchor+13.,TESS,920.)]:
        t=np.arange(start,stop,dt);t=t[rng.random(len(t))>.062]
        y=rng.normal(0,sigma,size=len(t))+510.*np.cos(1.3*t)-1370.*template(t,p,e,d,dt)
        series.append((t,y,dt))
    output=[]
    for sg in (1,-1):
        pieces=[prepare(t,y*sg,cad)for t,y,cad in series]
        peaks,grid=rank(r,pieces)
        found=[a for a in peaks if a['sign']==sg and abs(a['period']-p)<.001 and
                abs(phase(e,a['period'],a['epoch']))<.6*d and abs(phase(anchor,a['period'],a['epoch']))<.6*d]
        assert found
        best=max(found,key=lambda v:v['z'])
        data={m:pieces for m in ('main','fcor','sff','sap')}
        for h in peaks:
            if h['order']<=3 or h['review']:stress(h,data,np.array([]))
        score,rows,main=stress(best,data,np.array([]))
        alternatives=list(alias_grid(r,pieces,best,main))
        assert best['review']and any(v['original']for v in alternatives)
        output.append(dict(sign=sg,recovered=best['period'],estimated_depth=best['depth'],
                           z=best['z'],stable=score['stable_z'],n=best['n'],alternatives=len(alternatives)))
    assert abs(output[0]['z']-output[1]['z'])<1.e-7
    save(PLAN/'mock.json',dict(p=p,e=e,d=d,amplitude=1370.,results=output))
    print(output)


if __name__=='__main__':execute()
