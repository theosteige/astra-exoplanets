"""Audit and summarize the masked, cadence-weighted discovery pass."""
import json
from pathlib import Path
import pandas as pd
import numpy as np
from clean19_data import ROOT,OUT,read,pin,sha,emit
from block19_catalog import DEST
from block19_kernel import matching

DIGEST='1649d2b797db8f61c0e1a062709ba97606dfdd0615b364a250e6112dcdd0e9d4'


def audit():
    q=json.loads((ROOT/'results.json').read_bytes())
    assert q['plan']==DIGEST==sha((ROOT/'plan.json').read_bytes())
    for name,digest in q['products'].items():assert sha(Path(name).read_bytes())==digest
    d=read(ROOT/'visits.csv')
    idx=read(ROOT/'grid.csv.gz')
    c=read(ROOT/'correction.csv.gz')
    assert len(c)==536 and not c.duplicated(['epic','sample','side']).any()
    assert set(c.epic)==set(d.epic)
    assert c[c['sample']=='discovery'].epic.nunique()==244
    assert c[c['sample']=='native'].epic.nunique()==c[c['sample']=='added_gaps'].epic.nunique()==12
    assert not set(c.epic).intersection({'212359362','246245542'})
    known=read(ROOT/'known.csv');inj=read(ROOT/'injection.csv')
    match=read(ROOT/'matched.csv')
    assert len(match)==12 and len(known)==96 and len(inj)==44
    assert (match.native_left>=match.matched_left).all()and(match.native_right>=match.matched_right).all()
    old=read(OUT/'injection.csv')
    paired=inj.merge(old,on=['epic','sign'],validate='one_to_one',suffixes=('','_original'))
    for k in ['p','e','d','radius','depth']:
        assert np.array_equal(paired[k],paired[k+'_original'])
    discovery=idx[idx['sample']=='discovery']
    print('Cohort',discovery.epic.nunique(),'phases',discovery.phase_count.sum(),
          'supported',discovery.supported.sum(),flush=True)
    print('Control removal',int(match.native_left.sum()+match.native_right.sum()-match.matched_left.sum()-match.matched_right.sum()),
          'of',int(match.native_left.sum()+match.native_right.sum()))
    ko=known.groupby(['sample','sign',known.n_area.ge(3)]).recovered.agg(['size','sum'])
    print(ko)
    print(paired.groupby(['sign','radius'])[['recovered','recovered_original','prior_match']].sum())
    f=read(ROOT/'fold.csv.gz')
    f=f[f['sample']=='discovery']
    print('Retained',f.groupby('sign').size().to_dict())
    if not (ROOT/'review.csv').is_file():return
    y=read(ROOT/'review.csv')
    prior=read(OUT/'shortlist.csv')
    rows=[]
    for r in y.itertuples():
        phase=prior[(prior.epic==r.epic)&(prior.sign==r.sign)]
        matches=[v for v in phase.to_dict('records')if matching(v,r.period,r.epoch,r.duration)]
        half=[v for v in phase.to_dict('records')if matching(v,2.*r.period,r.epoch,r.duration)]
        rows.append(dict(previous=len(matches),previous_double=len(half),previous_count=len(phase)))
    y=pd.concat([y,pd.DataFrame(rows)],axis=1)
    m=read(DEST/'sample.csv')
    y=y.merge(m[['epic','tid','Gaia','tm_name','r','mass','t','Tmag','prv','prg','pmg','pem','n','sectors','limiting_r']],on='epic',validate='many_to_one')
    y['eligible']=y.optimistic&(y.radius<=2.5)
    print('Review',y.groupby('sign')[['supported','review','eligible','common','severe','opposing']].sum())
    emit(ROOT/'audit.csv',y)
    z=y[y.review|y.supported]
    print('Supported',z['sign'].value_counts().to_dict())
    print(z[z.sign==1].sort_values('z_clean',ascending=False)[
      'epic tid sign period epoch ratio radius z_clean z_raw drop_min core_min common severe opposing review eligible previous'.split()].round(4).to_string(index=False))


def release():
    q=json.loads((ROOT/'results.json').read_bytes())
    items={Path(k)for k in q['products']}
    items.update(ROOT/k for k in ('plan.json','authorized.json','results.json','REPORT.md'))
    if (ROOT/'audit.csv').exists():items.add(ROOT/'audit.csv')
    items.update([Path('postclean.py'),Path('cleanedge.py')])
    items.update(ROOT/k for k in ('edge_stats.csv','extrapolation.csv','edge_reference.csv.gz','rotation.csv'))
    doc={str(k):sha(k.read_bytes())for k in sorted(items)}
    pin(ROOT/'release.json',(json.dumps(doc,indent=2)+'\n').encode())
    print('Release',sha((ROOT/'release.json').read_bytes()),len(doc))


if __name__=='__main__':
    import sys
    audit()
    if '--release'in sys.argv:release()
