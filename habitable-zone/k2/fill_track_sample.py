"""Receipt and geometry audit for a disjoint, reset-free comparison test."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from fill_return_catalog import D,A,EP,PLAN as PRIOR,OUT as FIRST,INP,PDC_LOCK,LOCK,sha,stamp,sample,read,emit,save,offline
from fill_return_data import roster
from fill_return_verify import controls

PLAN=D/'fill_track'
OUT=Path('findings/fill_track')
SCOPE='Third C18 comparison sample only. Exact earlier SFF and SAP/PDC discovery receipts. No target 211407372 data, new observations, images or external archive.'


def distance(ra,de,r,d):
    a=np.sin(.5*np.deg2rad(ra-r))**2*np.cos(np.deg2rad(de))*np.cos(np.deg2rad(d))
    return 7200.*np.rad2deg(np.arcsin(np.sqrt(a+np.sin(.5*np.deg2rad(de-d))**2)))


def prepare():
    a=roster();b=controls()
    prior=set(a)|set(b)
    assert len(prior)==200
    u=read(D/'sample.csv')
    r,=u.loc[u.epic.eq(str(EP))].itertuples()
    p=read(D/INP['pdc']);p=p[p.code.eq(18)]
    s=read(D/INP['sff']);s=s[s.code.eq(18)]
    assert len(p)==len(s)==664 and set(p.epic)==set(s.epic)
    assert str(EP)not in set(p.epic)
    q=u[u.epic.isin(p.epic)&~u.known&u.control.isna()&~u.epic.isin(prior)].copy()
    q['dist']=distance(q.ra,q.dec,r.ra,r.dec)
    assert q.dist.min()>11000. and set(q.train)=={'5 18'}
    q['dm']=(q.mag-r.mag).abs()
    first=u[u.epic.isin(prior|{'211331236'})]
    assert len(first)==201
    assert set(a).issubset(first.epic) and set(b).issubset(first.epic)
    track=first[['ra','dec']].to_numpy().tolist()
    f=[];all_rows=[]
    for v in q.sort_values(['dm','epic']).itertuples():
        ra,de=np.array(track).T
        dist=distance(ra,de,v.ra,v.dec)
        ok=len(f)<100 and np.min(dist)>360. and v.dm<=1.95
        all_rows.append(dict(epic=v.epic,mag=v.mag,dist=v.dist,nearest_at_selection=np.min(dist),selected=ok))
        if not ok:continue
        track.append([v.ra,v.dec])
        j,=p[p.epic.eq(v.epic)].itertuples()
        k,=s[s.epic.eq(v.epic)].itertuples()
        assert j.channel!=53 and sample()[int(v.epic)].train==(5,18)
        m=json.loads((A/'pdc'/f'{v.epic}_c18.json').read_bytes())
        h=json.loads((A/'train'/f'{v.epic}_c18.txt.json').read_bytes())
        assert m['sha256']==j.sha256 and m['lock']==PDC_LOCK and m['channel']==j.channel
        assert h['sha256']==k.sha256 and h['lock']==LOCK and h['mode']=='train'
        assert all(int(t['camp'])==18 and str(t['epic'])==v.epic for t in (m,h))
        f.append(dict(epic=v.epic,tid=v.tid,ra=v.ra,dec=v.dec,mag=v.mag,dmag=v.dm,teff=v.t,channel=m['channel'],
             sep=v.dist,old=np.min(dist[:201]),pair=np.min(dist),role='track_calibration',campaign=18,
             pdc=m['sha256'],p_npz=m['npz'],p_url=m['url'],sff=h['sha256'],s_url=h['url'],utc=m['utc']))
    out=pd.DataFrame(f)
    print(out[['mag','dmag','teff','sep','old','pair']].describe().round(2).to_string())
    assert len(out)>=70
    emit(PLAN/'sample.csv',out)
    emit(PLAN/'static.csv',pd.DataFrame(all_rows))
    print('Roster hash',sha((PLAN/'sample.csv').read_bytes()),flush=True)


if __name__=='__main__':
    sys.addaudithook(offline)
    prepare()
