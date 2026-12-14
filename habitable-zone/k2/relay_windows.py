"""Post-search duty-cycle diagnostic. No scoring or use of return observations."""
import sys
import numpy as np
import pandas as pd
from scipy.stats import qmc
from relay_access import authorize,roster,read,PLAN,emit,OUT
from relay_search import get,clean
from relay_power import interval,count,times


def samples(t,dt,p,phase,d):
    first=phase+p*np.ceil((t[0]-d/2.-phase)/p)
    exposure=np.zeros_like(d)
    substantial=np.zeros_like(d)
    tc=first.copy()
    while np.any(tc<t[-1]+.5*d):
        n=np.searchsorted(t,tc+.5*d)-np.searchsorted(t,tc-.5*d)
        fraction=np.minimum(1.,n*dt/d)
        exposure+=fraction
        substantial+=fraction>=.75
        tc+=p
    return exposure,substantial


def inspect(r,files):
    data,_=get(r)
    k=clean(data['mix'])
    t=clean(data['pdc'])
    _,vis=times(r,files)
    a=qmc.Sobol(7,scramble=True,seed=int(r.epic)).random_base2(14)
    lower=max(4.,1.02*r.prv)
    upper=min(100.,.98*r.pem)
    p=lower*(upper/lower)**a[:,0]
    phi=p*a[:,1]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-(.94*a[:,2])**2)/24.
    n_k=count(interval(6),phi,p,d)
    n_t=count(vis[0],phi,p,d)
    n_r=count(interval(17),phi,p,d)  # calendar geometry only
    m_k,v_k=samples(k.t,k.cad,p,phi,d)
    m_t,v_t=samples(t.t,t.cad,p,phi,d)
    # Geometry only. Omit small differences in bin weights for two- or
    # three-point bins and ignore real noise variation within each mission.
    q=dict(epic=r.epic,sector=r.sector,n=len(p))
    for name,s,nom,frac,num in [('K2',k,n_k,m_k,v_k),('TESS',t,n_t,m_t,v_t)]:
        q.update({name+'_'+key:x for key,x in dict(
            retained=len(s.t),span=np.ptp(s.t),approx_days=len(s.t)*s.cad,
            duty=np.minimum(1.,s.cad*len(s.t)/np.ptp(s.t)),max_gap=np.max(np.diff(s.t)),
            nominal_visible=np.mean(nom>=1),any_visible=np.mean(frac>0),
            substantial_visible=np.mean(num>=1.),double=np.mean(num>=2.),
            frac_of_nominal=np.sum(frac)/np.sum(nom)).items()})
    q.update(nominal_both=np.mean((n_k>0)&(n_t>0)),actual_both=np.mean((v_k>0)&(v_t>0)),
             nominal_all=np.mean((n_k>0)&(n_t>0)&(n_r>0)),actual_and_nominal_return=np.mean((v_k>0)&(v_t>0)&(n_r>0)))
    return q


if __name__=='__main__':
    authorize(sys.argv[1])
    x=roster()[0].copy()
    x['n_short']=1
    files=read(PLAN/'tess.csv')
    cases=pd.DataFrame([inspect(r,files[files['mode']=='discovery']) for r in x.itertuples()])
    emit(OUT/'duty.csv',cases)
    print(cases.round(5).T.to_string())
