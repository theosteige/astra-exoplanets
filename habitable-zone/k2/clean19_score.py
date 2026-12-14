"""Frozen descriptive gates for the masked three-or-more-event pass."""
import numpy as np
from blockchallenge import neighbors,morphology
from block19_contrast import local


def passes(v):
    return (v['n']>=3 and v['strong']>=2 and v['min_arm']>=1.75 and v['z']>=5.30 and
            v['order']>=4.65 and v['drop']>=3.35 and v['chi']<=2.45 and abs(v['odd'])<=3.30 and
            .35<=v['radius']<=3.)


def challenge(r,v,blocks,clean,profiles):
    labels=dict(epic=r.epic,sign=v['sign'],rank=v['rank'])
    corrected=[(t,y)for t,y,w,s in clean]
    fits=[];events=[]
    for role,arms,degree,window in [('raw',blocks,1,3.75),('quadratic',blocks,2,4.),('residual',corrected,1,3.75)]:
        stat,detail=local(v,arms,degree,window,labels)
        fits.append(dict(**stat,model=role))
        if role!='residual':continue
        for q in detail:
            if not q['used']:continue
            t,y=arms['LR'.index(q['arm'])]
            peer=neighbors(profiles,str(r.epic),q['center'],v['duration'],v['sign'])
            wing=morphology(t,y,q['center'],v['duration'],v['sign'])
            events.append(dict(**q,**peer,**wing))
    usable=bool(events) and all(q['n']>=3 for q in fits)
    both=all(q['left']>=2. and q['right']>=2. for q in fits)
    sizes=[q['depth']for q in fits]
    radius=r.r*109.076*np.sqrt(1.e-6*np.mean(sizes[:2])) if min(sizes)>0. else np.nan
    consistent=all(q['chi']<=2.15 and (not np.isfinite(q['odd'])or abs(q['odd'])<=3.05)
                   and q['dominance']<=.68 for q in fits)
    formal=all(q['z']>=(6.20 if q['model']=='residual' else 5.65)
               and q['drop']>=3.50 and q['core']>=3.10 for q in fits)
    direct=sum(q['z_direct']for q in events)/np.sqrt(len(events))if events and all(q['valid']for q in events)else np.nan
    common=any(q['common']for q in events)
    severe=any(q['synchronous']and q['top']>=5. for q in events)
    worrisome=any(q['valid']and max(q['anti'],q['peak_wing'])>=max(4.3,.85*q['z_direct']) for q in events)
    measured=bool(events) and all(q['available']for q in events)
    supported=usable and both and consistent and formal and .35<=radius<=2.9
    review=supported and direct>=4.65 and not(common or severe or worrisome)
    row=dict(**labels,period=v['period'],epoch=v['epoch'],duration=v['duration'],ratio=v['ratio'],
             n_forecast=v['n_forecast'],usable=usable,common=common,severe=severe,comparison=measured,
             opposing=worrisome,direct=direct,z_raw=fits[0]['z'],z_quad=fits[1]['z'],z_clean=fits[2]['z'],
             drop_min=min(q['drop']for q in fits),core_min=min(q['core']for q in fits),radius=radius,
             optimistic=r.prv<=v['period']<=r.pem,conservative=r.prg<=v['period']<=r.pmg,
             supported=supported,review=review)
    return row,fits,events
