"""Sign-symmetry and transit-retention checks using entirely synthetic observations."""
from types import SimpleNamespace as NS
import json
import numpy as np
from drift_kernel import observables,series,CAD,compiled,phase
from imaged_kernel import search,locate,template
from drift_inventory import PLAN,pin

def test(flavor='main'):
    r=NS(r=.355,mass=.339,prv=22.,prg=32.,pem=94.,lum=.014,blend=.01)
    p,e,d=36.85012,2328.65,.116
    rng=np.random.default_rng(426708)
    h=[]
    for c,a,n in [(5,2306.7,3670),(18,3418.5,2480)]:
        u=np.arange(n)
        t=a+CAD*u
        x=((u%13)/12.-.5)*.66+.015*rng.standard_normal(n)+.055*np.sin(t*.53)
        y=.04*x+.0025*rng.standard_normal(n)
        b=.024*x-.083*x*x+.25*y-.006*np.sin(t*1.25)
        z=2.e4*np.exp(b+rng.normal(0.,.00029,n))
        q=np.where((u%13==5)|(rng.random(n)<.025),1,0)
        raw=dict(TIME=t,POS_CORR1=x,POS_CORR2=y,SAP_QUALITY=q,SAP_FLUX=z,PDCSAP_FLUX=z)
        h.append(observables('synthetic',c,raw,[]))
    clean=[series(g,flavor)for g in h]
    rec=[]
    for sign in (1,-1):
        amp=1180.*sign
        pieces=[series(g,flavor,inject=(p,e,d,amp))for g in h]
        hits,_=search(r,pieces[:1],pieces[1:],True)
        print('Stage, noise',flavor,[(round(v.sig),round(v.sigma_roll))for v in pieces])
        delta_z=0.;frac=[]
        for j,v in enumerate(pieces):
            a=locate([v],p,e,d);b=locate([clean[j]],p,e,d)
            delta_z+=sign*(a['z']-b['z'])
            frac.append((a['depth']-b['depth'])/amp)
        match=[w for w in hits if w['sign']==sign and abs(w['period']-p)<.002*p and abs(phase(e,w['period'],w['epoch']))<.5*d]
        print('Signed mock',sign,len(match),round(delta_z,3),frac,flush=True)
        assert min(frac)>.70 and max(frac)<1.22
        rec.append(dict(flavor=flavor,noise=[round(v.sig,4)for v in pieces],sign=sign,n=len(match),increment=round(delta_z,5),throughput=[round(v,5)for v in frac],
             period=round(match[0]['period'],8)if match else None,rating=round(match[0]['rating'],6)if match else None))
    return rec


if __name__=='__main__':
    import sys
    r=test("single")+test()
    assert all(v["n"]for v in r if v["flavor"]=="main")
    if '--save'in sys.argv:pin(PLAN/'mock.json',(json.dumps(r,indent=2)+'\n').encode())
