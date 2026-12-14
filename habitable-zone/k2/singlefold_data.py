"""Verify the one-visit design before exposing only the assigned C5 or C6 series."""
import csv
from functools import lru_cache
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import numpy as np
import continuation_fetch,everest_fetch
from acquire import D,sha,retrieve,sample
from coherent_data import offline,scale
from search import CAD,series
from singlefold_catalog import DEST,CONTROL

ACTIVE=None


def authorize(seal):
    global ACTIVE
    if not __debug__:raise RuntimeError('Do not disable assertions')
    sys.addaudithook(offline)
    b=(DEST/'split.json').read_bytes()
    if sha(b)!=seal:raise ValueError('Expected the signed design SHA-256')
    d=json.loads(b)
    for name,digest in d['inputs'].items():
        if sha(Path(name).read_bytes())!=digest:raise ValueError('Changed file '+name)
    ACTIVE=seal
    return d


@lru_cache()
def roster():
    if not ACTIVE:raise ValueError('Verify the design')
    parent=sample()
    later={int(r['epic'])for r in csv.DictReader((DEST/'reservations.csv').open())}
    selected={}
    for name in ('controls','sample'):
        for item in csv.DictReader((DEST/(name+'.csv')).open()):
            e=int(item['epic'])
            assert e not in selected and item['external_use']=='forbidden'
            r=parent[e]
            assert (int(item['train']),)==r.train and (int(item['test']),)==r.test
            assert (r.train[0],r.test[0])in ((5,16),(5,18),(6,17))
            if name=='controls':
                assert r.control and e in CONTROL and item['role']=='positive_control'
                assert item['later']=='forbidden' and r.train==(5,)
            else:
                assert e not in later and e not in CONTROL and item['role']=='discovery'
                assert item['later']=='reserved' and item['k2_excluded']==item['external_overlap']=='False'
                assert min(float(item[k])for k in ('pair_arcsec','K2_spent_or_reserved_arcsec'))>=105.
            params=vars(r).copy()
            params.update(role=item['role'],source=item['source'])
            for k in ('r','mass','t','lum','prv','prg','pmg','pem','dur_h','snr1'):params[k]=float(item[k])
            selected[e]=SimpleNamespace(**params)
    assert len(selected)==643
    return selected


@lru_cache()
def expected():
    items=list(csv.DictReader((DEST/'products.csv').open()))
    sources={(int(x['epic']),int(x['campaign'])):x for x in items}
    assert len(items)==len(sources)==643
    assert set(sources)=={(e,r.train[0])for e,r in roster().items()}
    return sources


def allowed(e,c):
    if c not in (5,6)or(e,c)not in expected():raise ValueError('Unassigned pair')
    r=roster()[e];q=expected()[e,c]
    assert r.train==(c,)and c not in r.test and q['role']==r.role and q['source']==r.source
    return r,q


def inputs(e,c):
    r,q=allowed(e,c)
    module={'everest':everest_fetch,'everest2':continuation_fetch}[r.source]
    file,receipt=module.source(e,c)
    assert receipt['sha256']==q['FCOR'] and receipt['url']==q['FCOR_prefix']
    with np.load(file,allow_pickle=False)as z:
        t,f,flags=z['t'],z['f'],z['q'].astype(int)
    b,m=retrieve(e,c)
    assert sha(b)==q['SFF']==m['sha256']
    assert int(m['epic'])==e and int(m['camp'])==c and m['mode']=='train'
    u,y=series(b)
    resets=t[(flags&1572864)!=0]
    sel=(flags&(1130799|8192|2048))==0
    t,f,flags=t[sel],f[sel],flags[sel]
    assert len(t)>200 and len(u)>200 and np.all(np.diff(t)>0)
    f=(f/np.median(f)-1.)*1.e6
    idx=np.clip(np.searchsorted(u,t),1,len(u)-1)
    idx-=abs(t-u[idx-1])<abs(t-u[idx])
    shared=abs(t-u[idx])<.0001
    assert len(set(idx[shared]))==sum(shared)
    mixed=f.copy();mixed[shared]=.75*f[shared]+.25*y[idx[shared]]
    gaps=.5*(t[1:]+t[:-1])[np.diff(t)>1.5*CAD]
    fc=[(c,t,f,scale(t,f),np.unique(np.r_[resets,gaps]),flags)]
    ss=[(c,u,y,scale(u,y))]
    info=dict(epic=e,campaign=c,source=r.source,role=r.role,n_fcor=len(t),n_sff=len(u),
              n_shared=sum(shared),first=t[0],last=t[-1],sigma_fcor=fc[0][3],sigma_sff=ss[0][3])
    return (t,mixed),fc,ss,info
