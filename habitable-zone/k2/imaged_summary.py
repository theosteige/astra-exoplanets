"""Report every hypothesis class, positive controls and conditional recovery, preserving nulls."""
import json
import sys
from pathlib import Path
import pandas as pd
from imaged_access import PLAN,PERMIT,RESULTS,authorize,allocation,read,emit,save,sha,ledger


def summary(digest):
    authorize(digest)
    clocks=read(RESULTS/'scores.csv.gz')
    ctl=read(RESULTS/'known.csv')
    inn=read(RESULTS/'inner.csv')
    inj=read(RESULTS/'injection.csv')
    groups=read(PLAN/'sample.csv')
    source=json.loads(ledger().read_bytes())
    ndata={(a['tic'],a['sector'])for a in source}
    assert len(source)==21 and ndata==set(allocation()[0])
    approved=json.loads(PERMIT.read_bytes())
    assert all(r['requested_utc']>=approved['opened_utc']for r in source)
    assert len(ctl)==18 and ctl.name.nunique()==9 and set(ctl.sign)=={-1,1}
    assert len(inj)==48 and inj.blind.sum()==6
    assert set(inj.epic)==set(groups.epic)
    scenes=[]
    for s in groups.itertuples():
        for sg in (1,-1):
            for pair in (False,True):
                q=clocks[(clocks.epic==s.epic)&(clocks.sign==sg)&(clocks.n.eq(2)==pair)]
                top=q.sort_values('rating',ascending=False).head(1)
                d=dict(epic=s.epic,tid=s.tid,role=s.role,sign=sg,class_events='two'if pair else 'multiple',
                       retained=len(q),pass_clocks=int(q.review.sum()),pass_any=bool(q.review.any()))
                for key in ('rating','period','epoch','z','z_k2','z_tess','drop','ratio','radius','flux','n','review'):
                    d[key]=None if top.empty else top[key].iloc[0]
                scenes.append(d)
    m=pd.DataFrame(scenes)
    emit(RESULTS/'per_star.csv',m)
    print('Selected clocks',clocks.groupby(['role','sign']).review.agg(['sum','count']))
    print('Hosts per class',m.groupby(['role','class_events','sign']).pass_any.sum())
    print('Published controls above fixed z=4',len(ctl[(ctl.sign==1)&(ctl.z>=4.)]),'of',ctl.name.nunique())
    print('Catalogued inner K2 controls above fixed z=4, total',inn[inn.sign==1].groupby('part').z.agg([lambda v:(v>=4.).sum(),'count']))
    print('Conditional signed injections above fixed z=4',inj.groupby(['role','radius','sign']).fixed_z.agg([lambda v:(v>=4.).sum(),'count']))
    print('Blind matching and review',inj[inj.blind][['epic','radius','sign','recovered','review','best_z']].to_string(index=False))


def manifest(files):
    packet={str(f):sha(f.read_bytes())for f in sorted(files)}
    save(RESULTS/'release.json',packet)
    print('release',len(packet),sha((RESULTS/'release.json').read_bytes()))


if __name__=='__main__':
    summary(sys.argv[1])
    if '--seal'in sys.argv:
        items={Path('imaged_summary.py')}
        items.update(p for p in RESULTS.iterdir()if p.is_file()and p.name!='release.json')
        manifest(items)
