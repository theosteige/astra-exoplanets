"""Synthetic only. Blind grid runs for short events, impulses, absence and missed windows."""
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from deep_kernel import build,fold,template,CAD
from deep_diagnostics import match
from interlock_score import score_fixed
from compacts_status import subset
from search import phase
from block19_catalog import emit
from interlock_mock import exercise,P
from interlock_shape import finite
def simulate():
    tests=[]
    for k,(name,r0,m0,p,days,noise,amp)in enumerate([
         ('short',.145,.113,6.14,76,1350,5000),('long',.266,.255,17.42,78,540,2400),
         ('sparse',.300,.260,21.17,75,610,1600),('spike',.217,.190,10.75,73,610,3200),
         ('missing',.246,.220,12.44,77,610,3200),('blank',.264,.255,14.61,80,600,0)]):
        rng=np.random.default_rng(760553+k)
        rg=.98*p;d=1.815*r0*(p/m0)**(1./3.)*.872/24.
        r=NS(epic=k,role='discovery',train=(6,),r=r0,mass=m0,prv=.726*p,prg=rg,pmg=3.21*p,pem=3.45*p,
             lum=(p/365.256)**(4./3.)*m0**(2./3.),dur_h=1.815*r0*(rg/m0)**(1./3.))
        t=2386.+np.arange(int(days/CAD))*CAD
        epoch=t[0]+1.894
        t=t[(rng.random(len(t))>.034)&(abs(t-2424.)>.69)]
        # Fixed astrophysical signs and thermal glitches. Reversing every
        # flux value leaves all candidate clock rankings sign symmetric.
        x=phase(t,p,epoch);h=template(t,p,epoch,d,CAD)
        common=rng.normal(0.,noise,len(t))
        common[1:]+=.19*common[:-1]
        common+=610.*np.sin((t-2387.)*2.*np.pi/6.38)
        if name=='spike':h=(np.abs(x)<.5*CAD)*d*.865/CAD
        near=np.abs(x)<.5*(d+CAD)
        mask=(np.sin(t*2*np.pi/3.91)>.99)
        if name=='missing':mask|=near
        f=common+noise*.38*rng.standard_normal(len(t))-amp*h
        s=common+noise*.59*rng.standard_normal(len(t))-.89*amp*h
        for sign in (1,-1):
            u=NS(t=t,c=6,e=k,reset=np.array([]),flag=np.zeros(len(t),int),f=f*sign,s=s*sign)
            a=NS(basic=u,clean=subset(u,~mask),strict=subset(u,~mask),marked=t[mask],audit={})
            cases={6:build(a.clean)}
            hits,grids=fold(cases,r)
            same=[v for v in hits if v['sign']==sign and match(v,p,epoch,d)]
            v=same[0] if same else None
            result=score_fixed(a,r,cases,v)[0] if same else {}
            amended=finite(a,r,cases,v)[0]if same else {}
            tests.append(dict(**amended,case=name,sign=sign,t0=epoch,P=p,duration=d,depth=amp,phase_coverage=float(np.sum(h[~mask]**2)/np.sum(h*h)),grids=len(grids),
                trials=sum(k['phases_or_pairs']for k in grids),matched=bool(same),rank=result.get('rank',0),period=result.get('period',0.),
                profile=result.get('profile_pass',False),legacy=result.get('legacy_pass',False),ln_common=result.get('ln_common',0.),
                ln_impulse=result.get('ln_impulse',0.),robust=result.get('robust',False)))
    tab=pd.DataFrame(tests)
    print(tab[tab.sign==1][['case','P','duration','phase_coverage','trials','rank','profile','legacy','ln_common','ln_impulse','robust','ln_dt_impulse','ln_dt_pulses','dt_robust','finite_pass']].round(4).to_string(index=False))
    for g,v in tab.groupby('case'):
        for key in ('period','rank','ln_common','ln_impulse','robust','profile','legacy','trials'):
            assert np.isclose(v.iloc[0][key],v.iloc[1][key],atol=1.e-6,equal_nan=True),(g,key)
    return tab
if __name__=='__main__':
    s=simulate()
    if '--write'in __import__('sys').argv:
        pass
        emit(P/'local_grid.csv',s)
