"""Exploratory robustness of selected clocks, on the same approved exposures.

This is a sensitivity analysis, not a new test. It never reads C16.
"""
from pathlib import Path
import sys
import math
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.timeseries import LombScargle
from coherent_data import authorize,inputs,roster,scale
from coherent_kernel import CAD,phase
from coherent_search import save
from precision_stress import fit,aggregate,epochs
from search import mad

ROOT=Path('findings/coherent')
SEAL='00b9884c0bf4d488ccb1fcb1f78c91e6f0a55f142da01df6133db67493e829b3'


def controls():
    hits=pd.read_csv(ROOT/'trials.csv.gz')
    known=pd.read_csv(ROOT/'controls.csv')
    rows=[]
    for ref in known.itertuples():
        m=hits[(hits.epic==ref.epic)&(abs(hits.period/ref.p-1.)<.0025)]
        for _,v in m.iterrows():
            dt=abs(phase(v['first'],ref.p,ref.epoch))/v.duration
            du=abs(phase(v['last'],ref.p,ref.epoch))/v.duration
            rows.append(dict(epic=ref.epic,name=ref.name,reference=ref.p,sign=v.sign,p=v.period,
                             score=v.rating,c5_offset=dt,c18_offset=du,loose=max(dt,du)<1.,
                             tight=max(dt,du)<.25))
    save('catalog_offsets',rows)


def modes(fc,ss):
    for model in ('base','zero','buffer','narrow','quadratic','opposite','third'):
        data=[]
        for c,t,y,s,gaps,q in fc:
            keep=np.ones(len(t),bool)
            if model in ('zero','buffer'):keep&=q==0
            if model=='buffer'and len(gaps):
                keep &= (cKDTree(gaps[:,None]).query(t[:,None])[0]>1.15*CAD)
            data.append((c,t[keep],y[keep],s))
        yield 'FCOR',model,data
        if model in ('base','narrow','quadratic','opposite','third'):
            yield 'SFF',model,ss


def local(data,v,p,model,sign):
    records=[]
    d=v.d
    t0=v['first']+(p*.50 if model=='opposite' else 0.)
    if model=='third':p=p/3.
    for c,t,y,s in data:
        if len(t)<50:continue
        for n in epochs(t,t0,p):
            if model=='third'and n%3==0:continue
            tc=t0+n*p
            degree=(2 if model=='quadratic' else 1)
            radius=2.0 if model=='narrow' else 4.0 if model=='quadratic' else 3.0
            stat=fit(t,y,s,tc,d,sign,degree,radius)
            if stat is not None:records.append(dict(camp=c,cycle=n,**stat))
    stats=aggregate(records)
    for c in (5,18):
        part=[r for r in records if r['camp']==c]
        stats['visit'+str(c)]=aggregate(part).get('z',np.nan)
    return stats,records


def clocks(v,fc,ss):
    star=dict(epic=v.epic,sign=v.sign,p=v.p,first=v['first'],duration=v.d,cycles=v.cycles)
    rows=[];all_events=[];aliases=[]
    for label,model,data in modes(fc,ss):
        key=dict(**star,source=label,model=model)
        stats,events=local(data,v,v.p,model,v.sign)
        rows.append(dict(**key,**stats))
        if model in ('zero','base','buffer'):
            all_events.extend(dict(**key,**rec)for rec in events)
        if model!='base':continue
        for k in range(-4,5):
            if v.cycles+k<=0:continue
            # These anchors are fixed near the midpoint of each discovery
            # campaign. An alternative with identical endpoint events can
            # therefore be stronger than this restricted diagnostic implies.
            period=v.p*v.cycles/(v.cycles+k)
            alt,_=local(data,v,period,model,v.sign)
            aliases.append(dict(**key,change=k,period=period,**alt))
    return rows,all_events,aliases


def rotation(e,fc):
    result=[]
    for c,t,y,s,gap,q in fc:
        keep=q==0
        if sum(keep)<300:continue
        vals=y[keep]-np.median(y[keep]);floor=5.*mad(vals)
        ls=LombScargle(t[keep],np.clip(vals,-floor,floor))
        freq,pow=ls.autopower(minimum_frequency=1./min(50.,.5*np.ptp(t)),maximum_frequency=8.,
                              samples_per_peak=12,method='fast')
        best=np.argmax(pow)
        result.append(dict(epic=e,campaign=c,period=1./freq[best],power=pow[best],n=sum(keep),
                           scatter=mad(vals),white=s))
    return result


def run():
    controls()
    raw=pd.read_csv(ROOT/'leaders.csv')
    rows=[];events=[];aliases=[];periods=[]
    # Evaluate every dimming leader and equally many highest-ranked controls
    # in each corresponding event-count group. This comparison is descriptive.
    groups=[]
    for two in (False,True):
        q=raw[(raw.n==2)==two]
        pos=q[q.sign==1]
        groups.extend([pos,q[q.sign==-1].head(len(pos))])
    hosts=pd.concat(groups,ignore_index=True)
    for e,g in hosts.groupby('epic'):
        _,fc,ss,_,_=inputs(int(e))
        periods+=rotation(int(e),fc)
        for _,v in g.iterrows():
            a,b,c=clocks(v,fc,ss)
            rows+=a;events+=b;aliases+=c
            if v.sign>0:
                print(e,round(v.p,5),*[round(float(x.get('z',np.nan)),2)for x in a[:5]],flush=True)
    save('stress',rows);save('stress_events',events);save('cycle_offsets',aliases)
    save('periodograms',periods)


if __name__=='__main__':
    authorize(SEAL)
    run()
