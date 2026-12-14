"""Compile and independently audit the completed six-star discovery experiment."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from compat_fill import a,check,AUTH
from transport_fill import valid_path,LOCK,PERMIT

P=a.OUT
load=lambda x:pd.read_csv(P/(x+'.csv'),dtype={'epic':str,'tid':str})


def tally(df):
    by=[]
    for (radius,sg),g in df.groupby(['radius','sign']):
        q=g[g.budget.eq(True)]
        v=q[q.visible.eq(True)]
        h=g[g.blind.eq(True)]
        used=q[q.status.eq('evaluated')]
        assert len(q)==72 and not q.duplicated(['epic','draw']).any()
        assert not h.duplicated('epic').any()
        assert (q.draw<12).all()
        by.append(dict(radius=radius,sign=sg,draws=len(q),covered=len(v),usable=len(used),
            median_fixed=q.fixed.median(),median_covered=v.fixed.median(),
            high_both=int(((q.fixed>=7.25)&(q.k2>=2.75)&(q.tess>=2.75)).sum()),
            median_transfer=v.throughput.median(),full_searches=len(h),
            matched=int(sum(h.matched.eq(True))),review=int(sum(h.review.eq(True)))))
    return pd.DataFrame(by)


def main(transport,revision,digest):
    assert a.sha(LOCK.read_bytes())==transport
    for name,h in json.loads(LOCK.read_bytes()).items():
        assert a.sha(Path(name).read_bytes())==h,name
    assert json.loads(PERMIT.read_bytes())['transport']==transport
    check(revision)
    a.authorize(digest)
    approval=json.loads(AUTH.read_bytes())
    assert approval['registration']==digest and approval['compatibility']==revision
    x,v,_,_,_=a.roster()
    acq=json.loads((P/'source.json').read_bytes())
    assert len(acq)==len(v)==9
    for visit in v.itertuples():
        name=visit.tid+'_'+str(visit.sector)
        f=P/'receipts'/(name+'.json')
        assert a.sha(f.read_bytes())==acq[str(f)]
        h=json.loads(f.read_bytes())
        records=json.loads((P/'network'/(name+'.json')).read_bytes())
        if name=='715179_91':
            assert len(records)==3 and all(r['status']==303 and r['bytes']==0 for r in records)
            keep=P/'network'/(name+'_restored.json')
            if not keep.exists():a.pin(keep,(a.DATA/'replay'/(name+'_0.json')).read_bytes())
            records=json.loads(keep.read_bytes())
        if visit.method=='TESSCut':
            stage=json.loads((P/'staging'/(name+'.json')).read_bytes())
            assert stage['mast_code']==303 and stage['bytes']==0 and stage['result']==200
            assert stage['url']==visit.url and valid_path(visit.url,stage['destination'])==name
            assert records[-1]['zip_sha256']==stage['zip_sha256']
        assert h['url']==visit.url==records[-1]['url']
        assert h['method']==visit.method and h['sha256']==records[-1]['raw_sha256']
        assert records[-1]['status']==200
    idx=load('signed_index')
    assert len(idx)==12 and (idx.groupby('sign').size()==6).all()
    assert not idx.duplicated(['epic','sign']).any() and set(idx.epic)==set(x.epic)
    found=load('clocks')
    di=load('diagnostics')
    assert idx.retained.sum()==len(found) and idx.review.sum()==found.review.sum()==di.review.sum()
    assert idx.stress.sum()==di.stress_pass.sum()
    assert (di.review | ~di.stress_pass).all()
    for row in idx.itertuples():
        w=found[(found.epic==row.epic)&(found.sign==row.sign)]
        g=di[(di.epic==row.epic)&(di.sign==row.sign)]
        assert len(w)==row.retained and w.review.sum()==row.review==g.review.sum() and g.stress_pass.sum()==row.stress
    inv=load('inventory')
    science=inv[inv['mode'].eq('main')]
    assert set(zip(science.tid,science.sector))==set(zip(v.tid,v.sector))
    ctr=load('controls')
    ans=ctr[ctr.sign.eq(1)&ctr.method.isin(('mix','main'))].copy()
    assert len(ans)==12
    assert ans.groupby('mission').size().to_dict()=={'K2':4,'TESSCut':5,'TGLC':3}
    for key,g in ctr.groupby(['mission','planet','method','sector']):
        assert set(g.sign)=={-1,1} and len(g)==2 and abs(g.z.sum())<1.e-5,key
    power=tally(load('injections'))
    a.emit(P/'sensitivity_observed.csv',power)
    print(idx.to_string(index=False))
    print(ans[['mission','planet','sector','n','z','depth']].round(3).to_string(index=False))
    print(science[['epic','tid','method','sector','usable','n','hourly']].round(2).to_string(index=False))
    print(power.round(3).to_string(index=False))
    for sign,g in di.groupby('sign'):
        w=g[g.stress_pass]
        print('sign',sign,'retained',len(found[found.sign.eq(sign)]),'examined',len(g),'review',sum(g.review),'stress',len(w))
        if len(w):print(w[['epic','period','epoch','z','main_zk','main_zt','stable_z','area_radius']].head(8).round(5).to_string(index=False))


if __name__=='__main__':main(*sys.argv[1:])
