"""Numerical checks on deterministic artificial cadences, no survey data."""
from types import SimpleNamespace as NS
import numpy as np
import pandas as pd
from anchored_model import projection,templates,gather,detrend,field,empirical_cases
from anchored_catalog import G,emit
from search import CAD,phase

def fake(seed,c,start,depth,mode):
    rng=np.random.default_rng(seed)
    t=start+np.arange(1580)*CAD
    q=NS(period=8.017,epoch=4.12,duration=.098)
    H=templates(phase(t,q.period,q.epoch),q.duration)
    y=270.*rng.standard_normal(len(t))+350.*np.sin(t*1.89+seed)
    y-=depth*H[:,mode]
    return NS(c=c,t=t,f=y,s=y+190.*rng.standard_normal(len(t)),reset=t[::13]),q

def test():
    t=np.linspace(-.32,.32,27)
    for rho in (0.,.17,.55):
        K=projection(t,2.,rho)
        M=np.column_stack((np.ones(len(t)),t,t*t))
        assert np.max(abs(K@M))<1.e-12
        C=2.**2*np.power(rho,abs(t[:,None]-t[None,:])/CAD)
        Q=np.linalg.inv(C);K0=Q-Q@M@np.linalg.inv(M.T@Q@M)@M.T@Q
        assert np.allclose(K,K0,atol=1.e-10)
        # Projecting off an arbitrary impulse equals dropping that sample.
        k=len(t)//2;keep=np.arange(len(t))!=k
        cut=K-np.outer(K[:,k],K[k,:])/K[k,k]
        assert np.allclose(cut[np.ix_(keep,keep)],projection(t[keep],2.,rho))
    y=[]
    for kind,mode in [('transit',0),('pulse',1),('flare',3),('null',0)]:
        for sign in (1,-1):
            cases={}
            for c,start in ((5,0.),(18,1080.)):
                raw,q=fake(56+c,c,start,0. if kind=='null'else sign*1650.,mode)
                peers=[(fake(1200+i+c,c,start,0.,0)[0],i==0)for i in range(28)]
                z=field(raw,peers)
                cases[c]=detrend(raw,z,[q])
            v=empirical_cases(cases,q)
            r,_,_=gather(v,sign,details=True)
            y.append(dict(kind=kind,sign=sign,**r))
    g=pd.DataFrame(y)
    print(g[['kind','sign','n','z','wing','steady','ln_dt','ln_flare','ln_free','accepted']].round(2).to_string(index=False))
    assert g[g.kind.eq('transit')].accepted.all()
    assert not g[~g.kind.eq('transit')].accepted.any()
    emit(G/'synthetic.csv',g)
if __name__=='__main__':test()
