"""Fixed directions for one unopened K2 return and earlier disjoint analogs."""
from pathlib import Path
from functools import lru_cache
import json,sys,io,gzip,datetime,re
import numpy as np
import pandas as pd
from acquire import A,D,stamp,sample,LOCK,product,session,sha
from block19_catalog import read,emit,pin
from imaged_access import save
from fill_ensemble import TARGET,offline
from fill_pixels_plan import CTRL,PAIRS
from pdc import PLAN as PDC_LOCK
from everest_prefix import url as efurl
from check_products import address

PLAN=D/'fill_return'
OUT=Path('findings/fill_return')
DATA=A/'fill_return'
C18=OUT/'c18'
EP=int(TARGET)
SCOPE='Only EPIC 211407372 C18 K2SFF text, official light curve and EVEREST light-curve prefix. No other new products, pixels or epochs.'
BASE=Path('findings/fill_pixels')
INP=dict(pdc='pdc_inputs.csv',sff='inputs.csv',ev1='everest/receipts.csv',ev2='everest2/receipts.csv')


def addresses():
    assert sample()[EP].test==(18,)and sample()[EP].train==(5,)
    return dict(pdc=address(EP,18,'mast'),sff='https://archive.stsci.edu/hlsps/'+product(EP,18),
            everest=efurl(EP,18))


def sources():
    stamps={k:sha((D/name).read_bytes())for k,name in INP.items()}
    u=read(D/'sample.csv')
    r,=u.loc[u.epic.eq(TARGET)].itertuples()
    p=read(D/INP['pdc']);p=p[p.code.eq(18)]
    s=read(D/INP['sff']);s=s[s.code.eq(18)]
    a=read(D/INP['ev1']);a=a[(a.camp==18)&a.status.eq('available')].assign(directory='everest_light')
    b=read(D/INP['ev2']);b=b[(b.camp==18)&b.status.eq('available')].assign(directory='everest2')
    ev=pd.concat([a,b],ignore_index=True)
    assert len(s)==len(p)==664 and set(p.epic)==set(s.epic)
    assert len(ev)==366 and ev.epic.is_unique and set(ev.epic).issubset(s.epic)
    for f in (s,p,ev):
        assert TARGET not in set(f.epic)and CTRL not in set(f.epic)
    q=u[u.epic.isin(p.epic)].copy()
    assert set(q.train)=={'5 18'}
    q['dist']=np.hypot((q.ra-r.ra)*np.cos(np.deg2rad(r.dec)),q.dec-r.dec)*3600.
    assert q.dist.min()>11000.
    q['dm']=(q.mag-r.mag).abs()
    raw=[];picked=[]
    x=q[q.epic.isin(ev.epic)&~q.known&q.control.isna()&(q.dm<1.)].sort_values(['dm','epic'])
    for v in x.itertuples():
        d=min([np.hypot((v.ra-ra)*np.cos(np.deg2rad(v.dec)),v.dec-dec)*3600. for ra,dec in picked],default=648000.)
        if d<315.:continue
        picked.append([v.ra,v.dec])
        j,=p[p.epic.eq(v.epic)].itertuples()
        k,=s[s.epic.eq(v.epic)].itertuples()
        m,=ev[ev.epic.eq(v.epic)].itertuples()
        assert j.channel!=53 and sample()[int(v.epic)].train==(5,18)
        base=A/'pdc'/f'{v.epic}_c18'
        pdmeta=json.loads(base.with_suffix('.json').read_bytes())
        sffmeta=json.loads((A/'train'/f'{v.epic}_c18.txt.json').read_bytes())
        emeta=json.loads((A/m.directory/f'{v.epic}_18.json').read_bytes())
        assert pdmeta['sha256']==j.sha256 and pdmeta['lock']==PDC_LOCK and pdmeta['channel']==j.channel
        assert sffmeta['sha256']==k.sha256 and sffmeta['lock']==LOCK and sffmeta['mode']=='train'
        assert emeta['sha256']==m.sha256 and emeta['url']==m.url
        assert all(int(h['camp'])==18 and str(h['epic'])==v.epic for h in (pdmeta,sffmeta,emeta))
        tag=D/('everest2'if m.directory=='everest2'else'everest')/'split.json'
        assert emeta['split']==sha(tag.read_bytes())
        raw.append(dict(epic=v.epic,tid=v.tid,ra=v.ra,dec=v.dec,role='spent_comparison',channel=j.channel,
            mag=v.mag,teff=v.t,dmag=v.dm,separation=v.dist,pair_prior=d,
            pdc=j.sha256,p_npz=pdmeta['npz'],p_url=pdmeta['url'],sff=k.sha256,s_url=sffmeta['url'],
            sub=m.directory,ev=m.sha256,e_npz=emeta['npz'],e_url=emeta['url'],ev_utc=emeta['utc']))
    control=pd.DataFrame(raw)
    assert len(control)>60 and control.epic.is_unique
    emit(PLAN/'control_stars.csv',control)
    save(PLAN/'static.json',dict(epic=EP,tic=int(r.tid),train=5,reserve=18,discovery_role='spent',
       measured_c18_directions=len(p),nearest=float(q.dist.min()),eve=len(ev),eligible=len(x),
       n_controls=len(raw),threshold=315.,source_hashes=stamps,registered=addresses()))
    print('Candidates, separated',len(x),len(raw),'control range',control.mag.min(),control.mag.max(),
          'closest',control.separation.min(),'pairwise lower bound',control.pair_prior.min())
    print('All comparison exposures are earlier discovery. Never open any control return.')


if __name__=='__main__':
    sys.addaudithook(offline)
    sources()
