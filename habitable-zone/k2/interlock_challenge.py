"""Independent randomized preflight at fixed trial clocks on synthetic photometry only."""
from types import SimpleNamespace as NS
from pathlib import Path
import numpy as np,pandas as pd
from interlock_shape import finite
from interlock_score import score_fixed
from deep_kernel import build,template,CAD
from compacts_status import subset
from block19_catalog import emit
from search import phase
P=Path('tmp/interlock')
def simulate():
    # Measure the effect of inaccurate starting clocks after a nominal
    # discovery fold, including injected negative and unphysical controls.
    rows=[]
    for j in range(24):
        rng=np.random.default_rng(732489106+j)
        rs=rng.uniform(.138,.244);ms=rs-.023
        p=rng.uniform(6.2,10.8)
        ds=1.815*rs*(p/ms)**(1./3.)/24.
        r=NS(epic=j,role='discovery',train=(5,),r=rs,mass=ms,prv=.79*p,prg=1.09*p,pmg=3.85*p,pem=4.22*p,
             lum=(p/365.256)**(4./3.)*ms**(2./3.),dur_h=24*ds*1.09**(1./3.))
        e=2308.+rng.random()*p
        t=2306.+np.arange(3550)*CAD
        t=t[(rng.random(len(t))>.04)&(abs(t-2331.18)>1.25)]
        d=ds*np.sqrt(1.-rng.uniform(0.,.81)**2)
        mask=(np.sin(t*2*np.pi/6.927)>.998)
        z=rng.normal(size=len(t));z[1:]+=.16*z[:-1]
        noise=rng.uniform(850.,1710.)
        f=(z+rng.standard_normal(len(t))*.43)*noise
        s=(z+rng.standard_normal(len(t))*.65)*noise
        q=p*(1.+rng.uniform(-.25,.25)*ds/np.ptp(t))
        e0=e+rng.uniform(-.14,.14)*ds+(q-p)/p*(e-np.mean(t))
        wd=ds*rng.uniform(.56,1.39)
        if j<16:kind='transit';loss=template(t,p,e,d,CAD)
        elif j<20:kind='impulse';loss=(abs(phase(t,p,e))<.5*CAD)*d*.865/CAD
        else:kind='blank';loss=np.zeros(len(t))
        amp=(1000.*rng.uniform(.93,1.63)/(109.076*rs))**2
        for sign in (1,-1):
            raw=NS(c=5,e=j,t=t,f=sign*(f-amp*loss),s=sign*(s-.89*amp*loss),flag=np.zeros(len(t),int),reset=np.array([]))
            a=NS(basic=raw,clean=subset(raw,~mask),strict=subset(raw,~mask),marked=t[mask],audit={})
            streams={5:build(a.clean)}
            v=dict(period=q,epoch=e0,duration=wd,sign=sign,duration_ratio=wd/ds/(q/p)**(1./3.))
            s0=score_fixed(a,r,streams,v)[0]
            x,s1,detail=finite(a,r,streams,v)
            rows.append(dict(j=j,sign=sign,kind=kind,P=p,d=d,depth=amp,amp_noise=amp/noise,width=wd,clock=q,tc=e,t0=e0,
                lncommon=s0['ln_common'],legacy=s0['legacy_pass'],robust=s0['robust'],**x))
            if j%5==0 and sign<0:print('completed',j,flush=True)
    q=pd.DataFrame(rows)
    assert len(q)==48
    for j,g in q.groupby('j'):
        for k in ('legacy','robust','finite_pass','lncommon','integrated','dt_z','ln_dt_impulse','ln_dt_pulses'):
            assert np.isclose(g.iloc[0][k],g.iloc[1][k],atol=1.e-6,equal_nan=True),(j,k)
    print(q[q.sign==1].groupby('kind')[['legacy','robust','finite_pass']].sum().to_string(),flush=True)
    return q
if __name__=='__main__':
    q=simulate()
    emit(P/'challenge.csv',q)
