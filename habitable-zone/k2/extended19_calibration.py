"""Coverage-aware legacy planet controls and injections in the observed calendar."""
import numpy as np
from block19_kernel import centers,shape,CAD
from block19_calibration import setup,inject,measure
from clean19_kernel import search


def counts(arms,p,e,d):
    visible=[];coverage=[]
    for t,y in arms:
        n=0
        for tc in centers(t[0],t[-1],p,e):
            h=shape(t-tc,d)
            coverage.append(h.sum()*CAD/(.87*d))
            if np.sum(h>.08)>=2 and coverage[-1]>=.50:n+=1
        visible.append(n)
    return dict(left=visible[0],right=visible[1],n_area=sum(visible),n_center=len(coverage),
             min_area=min(coverage)if coverage else 0.,can_repeat=min(visible)>=1 and sum(visible)>=3)


def known(r,arms,hits,clocks):
    rows=[]
    for q in clocks[clocks.epic==str(r.epic)].itertuples():
        p=q.pl_orbper;e=q.pl_tranmid-2454833.
        d=q.pl_trandur/24. if np.isfinite(q.pl_trandur)else r.dur_h/24.*(p/r.prg)**(1./3.)
        coverage=counts(arms,p,e,d)
        for sign in (1,-1):
            row=dict(epic=r.epic,stage=r.stage,name=q.pl_name,p=p,e=e,d=d,sign=sign,in_grid=q.period_in_grid)
            rows.append(dict(**row,**coverage,**measure(hits,p,e,d,sign)))
    return rows


def at_gap(r,inv,arms):
    clock=setup(r,inv,r.ordinal)
    # Align one theoretical center to a schedule hole visible in a training arm.
    # The injection is evaluated on the surviving timestamps only.
    rng=np.random.default_rng(287401+r.epic)
    holes=[]
    for t,y in arms:
        j=np.flatnonzero((np.diff(t)>1.5*CAD)&(np.diff(t)<2.5*CAD))
        holes.extend(.5*(t[j]+t[j+1]))
    if not holes:return None
    clock['e']=float(rng.choice(holes))
    assert clock['e']<inv['left']-.25 or clock['e']>inv['right']+.25
    return clock


def sensitivity(r,inv,arms,peers,hits):
    clocks=[]
    if r.ordinal%19==0:clocks.append(('calendar',setup(r,inv,r.ordinal)))
    if r.ordinal%37==0:clocks.append(('missing_center',at_gap(r,inv,arms)))
    for family,c in clocks:
        if c is None:
            yield dict(epic=r.epic,family=family,missing=True)
            continue
        p,e,d=c['p'],c['e'],c['d']
        coverage=counts(arms,p,e,d)
        for sign in (1,-1):
            augmented=inject(arms,c,sign)
            values,_,_,_=search(r,augmented,peers,inv,policy='balanced')
            prior=measure(hits,p,e,d,sign);found=measure(values,p,e,d,sign)
            yield dict(**c,**coverage,**found,sign=sign,family=family,prior_match=prior['recovered'],missing=False)
