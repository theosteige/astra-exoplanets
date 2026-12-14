"""Clean primary C16 decision plus one-sided vetoes on other quality masks."""
import numpy as np
from returnpair_score import assess,compact,verdict,local,LABELS,SIGNS,WINDOW,CAD
from returnpair_band import OPT,MASK
def subset(groups,ok):
    if ok.sum()<=500:return None
    t=groups['FCOR'][0]
    assert all(len(t)==len(v[0])and np.array_equal(t,v[0])for v in groups.values())
    return {k:(t[ok],y[ok],np.unique(np.r_[r,.5*(t[ok][1:]+t[ok][:-1])[np.diff(t[ok])>1.5*CAD]]))
            for k,(_,y,r)in groups.items()}
def score(groups,flags,post,competing=None,span=WINDOW,flag_times=None):
    # Groups already passed basic quality and timing checks. Require the
    # focal optimal aperture to be clean in the primary scoring function.
    clear=(flags&OPT)==0
    strict=(flags&(OPT|MASK))==0
    t=groups['FCOR'][0]
    if flag_times is None:flag_times=t[~clear]
    a=subset(groups,clear);b=subset(groups,strict)
    info=dict(all_count=len(t),clean_count=int(clear.sum()),strict_count=int(strict.sum()),optimal_in_timeline=len(flag_times))
    if a is None:return dict(mask=info,diagnostic=None,all=None,strict=None,eligible=0)
    check=assess(a,post,competing,span)
    def stress(traces):
        if traces is None:return None
        return {k:local(v,post,'line',span,False)for k,v in traces.items()}
    total=stress(groups);full=stress(b)
    d=np.median(post[:,2])
    events=check['products']['FCOR']['line']['events']
    # A complete supporting event cannot contain an optimal band in the
    # predicted contact interval, including one half-cadence of smearing.
    n=0
    for row in events:
        gap=np.min(abs(flag_times-row['center']),initial=1.e5)
        row['nearest_optimal_d']=float(gap)
        row['clean_support']=bool(row['sensitive']and not row['extra']and gap>.5*(d+CAD))
        n+=int(row['clean_support'])
    return dict(mask=info,diagnostic=check,all=total,strict=full,eligible=n)
def evaluate(score):
    check=score['diagnostic']
    if check is None:
        return dict(outcome='insufficient',rows=[dict(sign=sg,covered=False,recovered=False,eligible=0,reason='too few points')for sg in (1,-1)])
    pre=verdict(check);rows=[]
    main=check['products']['FCOR']['line']['events']
    for r in compact(check):
        sg=r['sign'];name='dip'if sg==1 else 'rise'
        all0=score['all']['FCOR'][name];sff=score['all']['K2SFF'][name]
        more=score['strict']['FCOR'][name]if score['strict']is not None else None
        support=sum(u['clean_support']and sg*u['z']>=1. for u in main)
        clean=(score['eligible']>=2 and support>=2)
        alt=(all0['covered']>=2 and all0['main']>0. and all0['z']>1. and sff['z']>0.)
        strict=(more is None or more['sensitive']<2 or (more['z']>0. and more['main']>0.))
        r.update(base_pass=r['recovered'],eligible=score['eligible'],confirmed_clean=support,uncut_z=all0['z'],uncut_ln=all0['main'],
                 strict_n=more['sensitive']if more else 0,strict_z=more['z']if more else None,strict_ln=more['main']if more else None,
                 reliable=bool(clean and alt and strict),covered=bool(r['covered']and score['eligible']>=2),
                 recovered=bool(r['recovered']and clean and alt and strict))
        rows.append(r)
    dim,anti=rows
    assert dim['sign']==1 and anti['sign']==-1
    result=('negative_control_alert'if anti['recovered']else 'absolute_recovery'if dim['recovered']else
         'insufficient'if not dim['covered']else 'unresolved_clock'if dim['consistent']and dim['reliable']else 'miss')
    for r in rows:r['base_outcome']=r['outcome'];r['outcome']=result
    return dict(outcome=result,rows=rows)
