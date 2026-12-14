"""Explore neighboring integer cycle counts without opening further visits.

Anchor the strongest fitted *individual* event in each campaign. For every
integer number of intervening cycles within the optimistic-zone search, fit
all other predicted windows. This is conditioned on the selected anchors.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from coherent_stress import ROOT,SEAL,authorize,inputs,roster,local
from coherent_search import save
from search import phase


def evaluate(v,details):
    e=int(v.epic);r=roster()[e]
    selected=details[(details.epic==e)&(abs(details.p-v.p)<1.e-5)&(details.sign==v.sign)&
                     (details.model=='base')&(details.source=='FCOR')]
    if not {5,18}.issubset(set(selected.camp)):return [],[]
    maxima=selected.loc[selected.groupby('camp').z.idxmax()].sort_values('camp')
    first,last=maxima.tc.to_numpy()
    _,fc,ss,_,masks=inputs(e)
    seeds=[('FCOR',[z[:4]for z in fc]),('SFF',ss)]
    zero=[(c,t[q==0],y[q==0],sigma)for c,t,y,sigma,g,q in fc]
    seeds.append(('zero',zero))
    lo=max(3.,.87*r.prv);hi=min(73.,1.09*r.pem)
    start=int(np.ceil((last-first)/hi));stop=int(np.floor((last-first)/lo))
    orig=round((last-first)/v.p)
    alias=[];details=[]
    for count in range(start,stop+1):
        p=(last-first)/count
        for label,obs in seeds:
            trial=v.copy();trial['first']=first
            stats,windows=local(obs,trial,p,'base',v.sign)
            others=[row for row in windows if row['cycle']not in (0,count)]
            w=np.array([row['error']**-2 for row in others])
            f=np.array([row['depth'] for row in others])
            extra=(w@f/np.sqrt(w.sum())) if len(w) else np.nan
            key=dict(epic=e,sign=v.sign,reference=v.p,source=label,first=first,last=last,cycles=count,
                     trial=p,selected=(count==orig),n_other=len(w),z_other=extra)
            alias.append(dict(**key,**stats))
            if count==orig:
                for row in windows:
                    z=[abs(q['center']-row['tc']) for q in masks if q['campaign']==row['camp']]
                    details.append(dict(**key,**row,anchor=(row['cycle']in (0,count)),
                                        nearest_mask_d=min(z,default=np.nan)))
    return alias,details


def run():
    a=pd.read_csv(ROOT/'leaders.csv')
    events=pd.read_csv(ROOT/'stress_events.csv')
    cases=a[(a.sign==1)&((a.rank_score>=4.9)|(a.role=='masked_prior'))]
    maps=[];details=[]
    for _,r in cases.iterrows():
        rows,windows=evaluate(r,events)
        maps+=rows;details+=windows
        high=[(round(a['trial'],5),round(a['z'],2),a['n'],round(a['z_other'],2))
              for a in rows if a['source']=='zero' and a['selected'] and a.get('n',0)]
        print(int(r.epic),high,flush=True)
    save('anchor_aliases',maps);save('anchor_tests',details)


if __name__=='__main__':
    authorize(SEAL)
    run()
