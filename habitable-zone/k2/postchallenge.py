"""Verify supplementary outputs and tabulate the signed diagnostic labels."""
import json
from pathlib import Path
import pandas as pd
import numpy as np
from blockchallenge import ROOT,OUT,read,emit,sha,pin

KEYS=['epic','sign','mode','rank']


def review():
    doc=json.loads((ROOT/'outcomes.json').read_bytes())
    assert doc['protocol']==sha((ROOT/'plan.json').read_bytes())
    for f,h in doc['products'].items():assert sha(Path(f).read_bytes())==h
    x=read(OUT/'eligibility.csv')
    y=read(ROOT/'review.csv.gz')
    allrows=x.merge(y,on=KEYS,validate='one_to_one')
    assert len(allrows)==len(x)==len(y)==622
    ev=read(ROOT/'events.csv.gz')
    rot=read(ROOT/'rotation.csv.gz')
    fit=read(ROOT/'fit.csv.gz')
    assert len(fit)==5*len(y)and len(rot)==2*len(y)
    k=ev.groupby(KEYS).agg(n_events=('center','size'),n_usable=('available','sum'),peer_count=('peers','min'),
        peak_link=('top','max'),peak_stack=('z_peer','max'),peak_opp=('opposite','max'),
        max_anti=('anti','max'),max_wing=('peak_wing','max'),max_clip=('core_share','max')).reset_index()
    p=rot.pivot(index=KEYS,columns='arm',values=['short_period','power'])
    p.columns=[f'{name}_{arm}'for name,arm in p]
    r=allrows.merge(k,on=KEYS,how='left',validate='one_to_one').merge(p.reset_index(),on=KEYS,validate='one_to_one')
    r['hz_size']=r.optimistic&r.nominal_size
    for key in ['robust','inspect','eligible_peers','peer_anomaly','one_link','wing','positive','assessed']:
        assert r[key].dtype==bool
    frames=[]
    for sg in (1,-1):
        for mode in ('many','pair','all'):
            for label,rows in [('full',r),('nominal',r[r.hz_size])]:
                q=rows[(rows.sign==sg)&((rows['mode']==mode)|(mode=='all'))]
                row=dict(scope=label,mode=mode,sign=sg,rows=len(q),stars=q.epic.nunique())
                for key in ('robust','inspect','eligible_peers','peer_anomaly','one_link','wing','positive','assessed'):
                    row[key]=int(q[key].sum());row[key+'_stars']=q[q[key]].epic.nunique()
                frames.append(row)
    summary=pd.DataFrame(frames)
    emit(ROOT/'decisions.csv.gz',r)
    emit(ROOT/'summary.csv',summary)
    emit(ROOT/'inspect.csv',r[r.inspect].sort_values(['sign','direct'],ascending=False))
    print(summary[['scope','mode','sign','rows','stars','robust','inspect','inspect_stars','eligible_peers','peer_anomaly','one_link','wing']].to_string(index=False))
    cols='epic tid mode sign period epoch ratio raw_radius n_min z_min drop_min direct peak_stack max_wing robust inspect optimistic'.split()
    print('Dim',r[(r.sign==1)&r.inspect][cols].sort_values('z_min',ascending=False).head(24).round(4).to_string(index=False),sep='\n')
    print('Examples',r[(r.sign==1)&r.epic.isin(['229028730','210923615','246257826','220510421','220600373'])][cols].head(16).round(4).to_string(index=False),sep='\n')


def release():
    q=json.loads((ROOT/'outcomes.json').read_bytes())
    items={Path(k)for k in q['products']}
    items.update(ROOT/k for k in ('plan.json','authorized.json','outcomes.json','decisions.csv.gz','summary.csv','inspect.csv','REPORT.md'))
    items.update([Path('postchallenge.py'),Path('blockchallenge_synthetic.py'),Path('blockedge.py'),Path('blockroll.py')])
    items.update(ROOT/k for k in ('edge.csv.gz','edge_events.csv.gz','edge_counts.csv',
                                  'C12_windows.csv.gz','C12_gaps.csv','C12_comparison.csv'))
    record={str(k):sha(k.read_bytes())for k in sorted(items)}
    pin(ROOT/'release.json',(json.dumps(record,indent=2)+'\n').encode())
    print('Release',len(record),sha((ROOT/'release.json').read_bytes()))


if __name__=='__main__':
    import sys
    review()
    if '--release'in sys.argv:release()
