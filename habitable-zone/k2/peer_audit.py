"""Summary and immutable inventory for both signs and the calibration controls."""
import sys
import numpy as np
import pandas as pd
from pathlib import Path
from peer_access import read,emit,check,dr,PLAN,OUT,sha


def summarize():
    x=read(OUT/'signed_index.csv')
    s=read(OUT/'injections.csv')
    old=read(dr.OUT/'injections.csv')
    c=read(OUT/'controls.csv')
    d=read(OUT/'diagnostics.csv.gz')
    h=read(OUT/'clock.csv.gz')
    assert x.epic.nunique()==s.epic.nunique()==73 and len(x)==len(s)==146
    assert len(c)==18 and c.planet.nunique()==9
    assert len(h)==x.retained.sum()and h.review.sum()==x.review.sum()==d.review.sum()
    assert len(d[d.stress_pass])==x.stress.sum()
    t=s.merge(old[['epic','sign','radius','z','blind','matched','review']],on=['epic','sign','radius'],suffixes=('','_old'),validate='one_to_one')
    t['fixed']=t.z>=5.;t['fixed_old']=t.z_old>=5.
    t['both']=(t.n5>0)&(t.n18>0)
    t['eligible']=t.status=='evaluated'
    counts=[]
    for name,g in [('all',t),('previously tested',t[t.blind])]+list(t.groupby('role')):
        for sg,v in g.groupby('sign'):
            q=dict(label=name,sign=sg,n=len(v),n_eligible=v.eligible.sum(),both=v.both.sum(),
                   median_z=v.z.median(),median_throughput=v.throughput.median())
            q.update({key:v[key].sum()for key in ('fixed','fixed_old','blind','matched','review','matched_old','review_old')})
            counts.append(q)
    a=pd.DataFrame(counts);emit(OUT/'calibration.csv',a)
    print('Controls',c[c.sign==1].z.min(),c[c.sign==1].z.max())
    print(x.groupby(['status','sign']).agg(n=('epic','size'),retained=('retained','sum'),review=('review','sum'),stress=('stress','sum')))
    print(a.iloc[:4].round(3).to_string(index=False))
    print('High scores')
    print(d[d.stress_pass][['epic','sign','period','epoch','z','stable','pdc_joint','main_joint','observed']].round(3).head(16).to_string(index=False))
    print('Positive max by star count',h[h.sign==1].epic.nunique(),'max',h[h.sign==1].z.max())


def close():
    assert (OUT/'REPORT.md').is_file()
    files={p for p in OUT.iterdir()if p.is_file()and p.name!='release.json'}
    files.update({PLAN/'registration.json',PLAN/'seal.json',Path('peer_audit.py')})
    dr.store(OUT/'release.json',{str(p):sha(p.read_bytes())for p in sorted(files)})


if __name__=='__main__':
    check(sys.argv[1]);summarize()
    if '--close'in sys.argv:close()
