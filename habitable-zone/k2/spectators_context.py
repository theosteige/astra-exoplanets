"""A separate signed clock and trial audit. No time series, return schedule or status reader."""
from pathlib import Path
import json,sys
from itertools import combinations
import numpy as np,pandas as pd
from block19_catalog import emit
from acquire import sha
from search import CAD
F=Path('findings/spectators');R=Path('design/spectators')
S=F/'context'
KEY=['epic','sign','rank']
SEAL='42da547ac75e7abf3a071157f161673ac4a18e448ccaaac1ca9499b9e4b7abf7'
def relation(a,b,d):
    if not len(a)or not len(b):return 0,np.inf,np.inf
    diff=np.abs(a[:,None]-b)
    # Transits of the same clock are many durations apart. This count
    # measures centers within half the shorter duration. Empty is unknown.
    both=np.r_[diff.min(axis=0),diff.min(axis=1)]
    return int((diff<=.5*d).sum()),float(both.max()),float(diff.min())
def groups(labels,links):
    # Group overlap transitively for descriptive accounting. Never reduce
    # the registered trial count using a connected chain of near matches.
    lookup=dict(zip(labels,labels))
    for a,b in links:
        v=lookup[a];w=lookup[b]
        if v==w:continue
        lookup={k:(min(v,w)if n in (v,w)else n)for k,n in lookup.items()}
    return lookup
def partition(labels,edges):
    # A direct, pairwise compatible group cannot be enlarged by a chain
    # through a failed or imprecise clock. Ranks give deterministic ties.
    near=set(edges)
    out=[];which={}
    for k in sorted(labels):
        for j,b in enumerate(out):
            if all((i,k)in near for i in b):
                b.append(k);which[k]=b[0];break
        else:out.append([k]);which[k]=k
    return which
def audit():
    assert sha((R/'registration.json').read_bytes())==SEAL
    decision=json.loads((F/'decision.json').read_bytes())
    assert decision['release']=='none'
    cat=pd.read_csv(R/'sample.csv').set_index('epic')
    def load(k):
        p=F/(k+'.csv.gz')
        if not p.is_file():return pd.DataFrame(columns=KEY)
        x=pd.read_csv(p)
        return x[x.epic.isin(cat.index)]
    labels=load('tests').set_index(KEY)
    re=load('reprofile').set_index(KEY)
    P=load('profiles')
    U=load('refit_profiles')
    assert len(labels)==decision['n_profiled'] and labels.index.is_unique and re.index.is_unique
    assert set(re.index)==set(labels[labels.dt_gate.eq(True)].index)
    def subset(x):
        if not len(x):return {}
        return {k:v.sort_values('center')for k,v in x[x.kept.eq(True)].groupby(KEY)}
    original=subset(P);refitted=subset(U)
    rows=[];contacts=[];traces={}
    metrics='period epoch duration R flux protected_z protected_drop protected_drop2 shape_n shape_z shape_wing protected_strong quiet_z steady_n steady_z fc_z ss_z without_rotation_z quad_z strict_z strict_n odd_max secondary_z near_power divisor residue_strong residue_median ln_common ln_less ln_repeat ln_guard ln_mirror combined'.split()
    for key,t in labels.iterrows():
        e,sign,k=key
        status=key in re.index
        q=re.loc[key]if status else t
        a=cat.loc[e];field=dict(epic=e,sign=sign,rank=k)
        u=(refitted if status else original).get(key,pd.DataFrame(columns=['cycle','center','depth','error','z','wing']))
        # Extrapolate to the first three recurrence centers at least 1,000
        # days after the first retained discovery event. This arithmetic
        # horizon has no connection to observatory geometry or scheduling.
        ref=min(u.center,default=q.epoch)
        cycles=np.ceil((ref+1000.-q.epoch)/q.period)+np.arange(3)
        clock=q.epoch+cycles*q.period
        dep=u.z.to_numpy();wing=u.wing.to_numpy()
        detail=dict(**field,nominee_period=t.period,nominee_epoch=t.epoch,nominee_duration=t.duration,
             integrated_mode=status,pass_primary=bool(t.finite_pass),phase_duration=t.get('d_dt',np.nan),
             margin_impulse=t.get('ln_dt_impulse',np.nan),margin_pulses=t.get('ln_dt_pulses',np.nan),
             exposure_support=len(dep),median_event_z=np.median(dep)if len(dep)else np.nan,
             worst_event_z=min(dep,default=np.nan),weak_wing=min(wing,default=np.nan),
             nonzero_wings=int(sum(wing>0.)),campaign=int(a.train),channel=int(a.channel),
             conservative=bool(a.prg<=q.period<=a.pmg),horizon_days=1000)
        detail.update({c:q.get(c,np.nan)for c in metrics})
        # Equal application to both signs. The lower envelope is a ranking
        # aid only. It confers no override and is not a calibrated z score.
        detail['weakest_stack']=min(q.steady_z,q.fc_z,q.ss_z,q.quiet_z,q.quad_z,q.without_rotation_z)
        detail['gap_sensitivity']=q.protected_z-q.steady_z
        rows.append(detail)
        traces[key]=(u.center.to_numpy(),clock,q.duration)
        for r in u.itertuples():
            contacts.append(dict(**field,campaign=int(a.train),channel=int(a.channel),center=r.center,z=r.z,wing=r.wing,
                       depth=r.depth,error=r.error,cycle=r.cycle,coverage=r.coverage,gap_flag=r.gap_flag))
    clocks=pd.DataFrame(rows);observed=pd.DataFrame(contacts)
    refs=observed[observed.z>=2.5]
    pairs=[];members=[]
    for (epic,sign),h in clocks.groupby(['epic','sign']):
        shared=[];same=[];both=[]
        for i,j in combinations(sorted(h['rank'].unique()),2):
            x,u,d=traces[epic,sign,i];y,v,g=traces[epic,sign,j]
            w=min(d,g)
            count,dt,nearest=relation(x,y,w)
            m,future,first=relation(u,v,w)
            discovery=(len(x)==len(y)==count and count>=3 and dt<=.5*w)
            prospective=(len(u)==len(v)==m and m>=1 and future<=.5*w)
            if count>=2:shared.append((i,j))
            if discovery:same.append((i,j))
            if discovery and prospective:both.append((i,j))
            pairs.append(dict(epic=epic,sign=sign,rank_a=i,rank_b=j,d_overlap=count,d_largest=dt,d_closest=nearest,
                d_duplicate=discovery,forecast_overlap=m,forecast_largest=future,forecast_closest=first,forecast_duplicate=prospective,
                cleared_both=bool(discovery and prospective),common_duration=w))
        for label,edges in [('shared',shared),('same_D',same),('same_D_and_prediction',both)]:
            g=groups(h['rank'],edges)
            for k,x in g.items():members.append(dict(epic=epic,sign=sign,rank=k,kind=label,component=x))
        for label,edges in [('pass_D',same),('pass_D_and_prediction',both)]:
            inds=h.loc[h.pass_primary,'rank']
            groups0=partition(inds,edges)
            for k in h['rank']:
                members.append(dict(epic=epic,sign=sign,rank=k,kind=label,component=groups0.get(k,0)))
    contacts2=[]
    for r in observed[observed.z>=1.75].itertuples():
        near=refs[(refs.campaign==r.campaign)&(refs.epic!=r.epic)&((refs.center-r.center).abs()<=CAD)]
        contacts2.append(dict(epic=r.epic,sign=r.sign,rank=r.rank,cycle=r.cycle,same=near[near.sign==r.sign].epic.nunique(),
                    opposite=near[near.sign!=r.sign].epic.nunique(),same_channel=near[near.channel==r.channel].epic.nunique(),
                    coincident=' '.join(map(str,sorted(set(near.epic))))))
    if contacts2:observed=observed.merge(pd.DataFrame(contacts2),on=KEY+['cycle'],how='left',validate='one_to_one')
    components=pd.DataFrame(members).pivot(index=KEY,columns='kind',values='component').reset_index()
    clocks=clocks.merge(components,on=KEY,validate='one_to_one')
    ranked=clocks.sort_values(['sign','pass_primary','weakest_stack','shape_wing','rank'],ascending=[False,False,False,False,True])
    for k,q in [('clocks',ranked),('events',observed),('pairs',pd.DataFrame(pairs))]:
        emit(S/(k+'.csv.gz'),q)
    for s in (1,-1):
        m=ranked[(ranked.sign==s)&ranked.pass_primary]
        print(s,'passing rows',len(m),'stars',m.epic.nunique(),'D overlap groups',m.groupby(['epic','pass_D']).ngroups,
              'D plus prediction groups',m.groupby(['epic','pass_D_and_prediction']).ngroups)
        print(m[['epic','rank','period','R','flux','weakest_stack','shape_wing','median_event_z','worst_event_z','near_power']].head(7).round(4).to_string(index=False))
    return clocks
if __name__=='__main__':audit()
