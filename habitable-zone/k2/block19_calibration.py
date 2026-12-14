"""Control clocks and matched signed injections. No actual hidden event data."""
import numpy as np
from block19_kernel import centers,matching,phase,shape,CAD
from block19_data import CONTROL,D,read


def known():
    x=read(D/'history.csv')
    y=x[x.epic.astype(int).isin(CONTROL)&(x.disposition=='CONFIRMED')&x.pl_tranmid.notna()&x.pl_orbper.notna()]
    rows=y.sort_values('default_flag',ascending=False,kind='stable').drop_duplicates('pl_name')
    assert len(rows)==24 and set(rows.epic.astype(int))==set(CONTROL)
    return rows.sort_values(['epic','pl_orbper']).reset_index(drop=True)


def measure(hits,p,e,d,sign):
    found=[v for v in hits if v['sign']==sign and matching(v,p,e,d)]
    found.sort(key=lambda q:-q['rating'])
    x=found[0]if found else {}
    return dict(recovered=bool(found),matched_mode=x.get('mode',''),rank=x.get('rank',0),
                fit=x.get('period',np.nan),score=x.get('rating',np.nan),mes=x.get('z',np.nan))


def assess(r,blocks,hits,clocks):
    assert r.epic in CONTROL
    rows=[]
    for q in clocks[clocks.epic==str(r.epic)].itertuples():
        p,e=q.pl_orbper,q.pl_tranmid-2454833.
        d=q.pl_trandur/24. if np.isfinite(q.pl_trandur) else r.dur_h/24.*(p/r.prg)**(1./3.)
        n=0
        for t,_ in blocks:
            for c in centers(t[0],t[-1],p,e):
                h=shape(t-c,d)
                if np.sum(h>.08)>=2 and h.sum()*CAD/d>=.435:n+=1
        for sg in (1,-1):
            x=measure(hits,p,e,d,sg)
            key=dict(epic=r.epic,name=q.pl_name,p=p,e=e,d=d,n_area=n,sign=sg,default=int(q.default_flag))
            rows.append(dict(**key,**x))
    return rows


def setup(r,inventory,ordinal):
    rng=np.random.default_rng(105321+r.epic)
    p=np.clip(r.prv*rng.uniform(1.08,1.46),3.,26.60)
    e=inventory['first']+rng.uniform(36.5,38.5)
    d=max(1.51*CAD,r.dur_h/24.*(p/r.prg)**(1./3.)*rng.uniform(.69,1.05))
    radius=1.6 if ordinal%2==0 else 2.25
    return dict(epic=r.epic,p=p,e=e,d=d,radius=radius,depth=r.depth1*radius**2)


def inject(blocks,clock,sign):
    assert sign in {1,-1}
    return [(t,y-sign*clock['depth']*shape(phase(t,clock['p'],clock['e']),clock['d']))
            for t,y in blocks]
