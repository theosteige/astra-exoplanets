"""Discovery-only differential checks of earlier TESS sectors beyond 100 pc.

Only the period search uses a globally flattened stream. Repeat each score with
local baselines on the separate reductions of the same visits. Never add them.
All filters and trial counts are identical for brightenings.
"""
import hashlib, json, time, sys, warnings
import numpy as np
import pandas as pd
import far_search as fs
import mixed_review as mr
from profile_events import measure
from review import rate

def pool(draft=True):
    x=fs.collect('scan',draft=draft)
    s=pd.DataFrame(r._asdict() for r in fs.verify()[0].values())
    y=x.groupby(['tic','kind','sign'],as_index=False).score.max().rename(columns={'score':'opp'})
    y['sign']*=-1
    x=x.merge(y,how='left',on=['tic','kind','sign']).fillna({'opp':5.7})
    x=x.merge(s['order tic rad mass tmag ts ruwe prv pem td d leak'.split()],on='tic',validate='many_to_one')
    k=(x['rank']<=6)&(x.sectors>=2)&(x.nvisit>=3)&x.rp.between(.19,3.05)&x.dr.between(.28,1.50)&(x.z>=5.15)
    return x[k].sort_values(['order','sign','kind','rank'],ascending=[True,False,True,True])

def run_one(tic,x):
    star=fs.adapt(fs.verify()[0][tic])
    data=fs.data_for(tic)
    digest=hashlib.sha256('\n'.join(m['sha256'] for m,*_ in data).encode()).hexdigest()
    assert (x.sources==digest).all()
    pieces=mr.spec(data)
    parts=None
    rows=[]
    for r in x.itertuples(index=False):
        ev=mr.events(pieces,r.P,r.T,r.D*1.12)
        out={k+'_'+key:v for k in ('p','s','q') for key,v in measure(ev,k,r.sign).items()}
        if min(out.get('p_z',0),out.get('s_z',0))>3.35:
            if parts is None:
                parts=[(mr.ms.prepare(*a,star.td/24),mr.periodogram(a[1],a[2]))for a in data if len(a[1])>150]
            out.update(mr.rivals(parts,r.P,r.T,r.D,r.sign))
        rows.append({**r._asdict(),**out})
    d=pd.DataFrame(rows)
    for key in 'extra_z amp rot_n q_z s_z p_rms p_z p_chi p_n p_peak p_drop p_worst'.split():
        if key not in d:d[key]=0.
    return rate(d)
def collect(draft=True):
    x=pool(draft)
    items=[]
    for tic in x.tic.unique():
        f=fs.SCAN/'local'/f'{tic}.csv.gz'
        if not f.exists() and draft:continue
        items.append(pd.read_csv(f))
    a=pd.concat(items,ignore_index=True).sort_values(['rating','tic'],ascending=[False,True])
    assert draft or len(a)==len(x)
    return a
def show(d,n=5):
    for sg in (1,-1):
        x=d[(d.sign==sg)&~d.harmonic&(d.p_n>=2)&(d.s_z>=3.)&(d.p_rms<2.6)]
        print('sign',sg,'n',len(x),'stars',x.tic.nunique(),'rated above 7',sum(x.rating>=7.))
        print(x.drop_duplicates('tic')['tic P rp dr z opp p_n p_z q_z s_z p_drop extra_z rating'.split()].head(n).round(2).to_string(index=False))
def execute():
    x=pool()
    print(len(x),x.tic.nunique(),flush=True)
    count=0
    ts=time.monotonic()
    for tic,g in x.groupby('tic',sort=False):
        f=fs.SCAN/'local'/f'{tic}.csv.gz'
        if f.exists():continue
        res=run_one(tic,g)
        fs.save(res,f)
        count+=1
        if count%10==0 or count in (1,2,3):print(count,tic,len(res),round(time.monotonic()-ts,1),flush=True)
    print('done',count,flush=True)
if __name__=='__main__':
    assert __debug__
    op=sys.argv[1]
    if op=='run':execute()
    elif op=='table':
        a=collect(draft=False)
        show(a)
        fs.save(a,fs.RPT/'review.csv.gz')
    else:raise ValueError(op)

