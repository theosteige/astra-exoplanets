"""Independent, signed activity diagnostics. Never changes the discovery screens."""
from collections import defaultdict
import numpy as np
from scipy.ndimage import median_filter
from serendip_search import stats
from triplet_data import CAD

def excursions(a):
    t,y=a.fc
    v=(y-median_filter(y,43,mode='nearest'))/a.inventory['sf']
    for j in np.flatnonzero(abs(v)>=4.5):
        sg=-int(np.sign(v[j]))
        w=(t>t[j]+.60*CAD)&(t<t[j]+6.5*CAD)
        prev=(t<t[j]-.60*CAD)&(t>t[j]-6.5*CAD)
        tail=np.sum(-sg*v[w]);lead=np.sum(-sg*v[prev])
        yield dict(epic=a.e,campaign=a.c,epoch=t[j],sign=sg,amplitude=abs(v[j]),
                   nlead=int(prev.sum()),ntail=int(w.sum()),rise=lead,decay=tail,
                   excess=tail-lead,flags=int(a.flags[j]))

def evaluate(a,r,study):
    flares=list(excursions(a))
    t=np.array([x['epoch']for x in flares])
    height=np.array([x['amplitude']for x in flares])
    sg=np.array([x['sign']for x in flares])
    grouped=defaultdict(list)
    rows=[]
    keys=('epic','campaign','track','sign','epoch','duration','period')
    for v in study['events']:
        dt=t-v['tc']
        support=.5*(v['duration']+CAD)
        # A same-sign core excursion could be a transit, so keep it in the
        # exterior stress and drop it only in the harsher all-points stress.
        core=abs(dt)<=support
        near=(dt>=-np.where(height>=12.,.65,.24)-support)&(dt<=.10+support)
        opposing=(sg!=v['sign'])&near
        affected=near&(~core|opposing)
        v.update(affected=bool(np.any(affected)),all_flag=bool(np.any(near)),opposing=bool(np.any(opposing)),
                 flank=float(np.max(height[near&~core],initial=0.)),
                 adverse=float(np.max(height[opposing],initial=0.)))
        grouped[tuple(v[k]for k in keys)+(v['source'],)].append(v)
    for key,group in grouped.items():
        q=dict(zip((*keys,'source'),key))
        for label,sel in [('all',group),('exterior',[x for x in group if not x['affected']]),
                           ('noexcursion',[x for x in group if not x['all_flag']]),
                           ('zero_bits',[x for x in group if x['source']=='offset' and x['flag']==0])]:
            if label=='zero_bits'and q['source']!='offset':continue
            v=stats(sel)
            rows.append(dict(**q,case=label,discard=len(group)-len(sel),**v))
    study['activity']=rows;study['excursions']=flares

def symmetric():
    from types import SimpleNamespace as NS
    t=np.arange(100)*CAD
    y=np.zeros(len(t));y[40:44]=[15.,7.,3.,1.]
    a=NS(e=0,c=0,fc=(t,y),inventory={'sf':1.},flags=t*0)
    def check(s):
        a.fc=t,y*s
        key=dict(epic=0,campaign=0,track='synthetic',sign=s,epoch=t[40],duration=CAD,period=24.*CAD)
        data={'events':[dict(**key,tc=tm,cycle=j,source='FCOR',info=1.,depth=1.)for j,tm in enumerate(t[[40,64,88]])]}
        evaluate(a,None,data)
        assert len(data['excursions'])==2 and all(u['sign']==-s for u in data['excursions'])
        assert [v['n']for v in data['activity']]==[3,1,1]
        return [v['z']for v in data['activity']]
    assert check(1)==check(-1)
