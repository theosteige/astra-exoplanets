"""Collect both signs including every failed and unavailable star."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from drift_access import OUT,store,sha,PLAN,verify,read
from drift_inventory import emit
from drift_transfer import SPENT


def finish(digest):
    verify(digest)
    x=read(OUT/'outcome.csv')
    z=read(OUT/'correlated.csv')
    core=read(OUT/'core.csv')
    g=z[z.leading].copy()
    assert len(g)==104 and len(z)==263 and len(x)==146 and x.epic.nunique()==73
    flags=[]
    for r in g.itertuples():
        a=core[core.group==r.group]
        assert len(a)==r.n
        high=((a.field_high>=3)&(a.field_high>=.1*a.field_n))
        jump=a.max_jump>.30
        gap=a.gap_cad>2.8
        weak=a.quad_snr<1.25
        sparse=a.field_n<25
        flags.append(dict(group=r.group,sign=r.sign,epic=r.epic,n=r.n,
                     field_cluster=int(high.sum()),few_peers=int(sparse.sum()),
                     nearby_jump=int(jump.sum()),local_gaps=int(gap.sum()),
                     weak_event=int(weak.sum()),pdc_z=r.pdc,area_radius=r.area_radius,nominal_hz=r.nominal_hz,
                     signal='no forecast'if r.sign==1 else 'mirror control'))
    f=pd.DataFrame(flags)
    emit(OUT/'stress_flags.csv',f)
    group=g.groupby(['epic','sign'],as_index=False).agg(groups=('group','size'),
          max_pdc=('pdc','max'),inside=('nominal_hz','sum'))
    y=x.merge(group,how='left',on=['epic','sign'],validate='one_to_one')
    for name in ('groups','inside'):y[name]=y[name].fillna(0).astype(int)
    y['decision']=np.select([y.status!='searched',y.review.eq(0),y.robust.eq(0),y.sign<0],
                            ['inadequate coverage','no review pass','no stress pass','mirror control'],
                            default='post-selection stress, no forecast')
    emit(OUT/'signed_index.csv',y)
    print(y.groupby(['sign','decision']).size())
    paths={p for p in OUT.glob('*')if p.is_file()and p.name!='release.json'}
    paths|={Path(v)for v in ['drift_audit.py','drift_close.py','drift_inner.py','drift_transfer.py',
                            'drift_checkpoints.py','imaged_events.py',*SPENT]}
    paths.update([PLAN/'registration.json',PLAN/'seal.json'])
    store(OUT/'release.json',{str(p):sha(p.read_bytes())for p in sorted(paths)})
    print('Digest',sha((OUT/'release.json').read_bytes()))


if __name__=='__main__':finish(sys.argv[1])
