"""Numerical access is limited to the exact 160 spent K2 reductions."""
from functools import lru_cache
from pathlib import Path
import os,sys,io,json,datetime,re
import numpy as np
import pandas as pd
from acquire import A,D,sha,stamp,session,sample
from coherent_data import offline
from pdc import extract
from drift_inventory import PLAN,OUT,read,pin

AUTH=OUT/'authorized.json'
SCOPE='73 paired C5 and C18 discoveries and 14 prior K2 discovery visits of 12 controls. No C16 or any external time series.'
OPEN=False


def store(p,v):pin(p,(json.dumps(v,indent=2,allow_nan=False)+'\n').encode())


@lru_cache()
def tables():
    x=read(PLAN/'sample.csv')
    c=read(PLAN/'controls.csv')
    z=read(PLAN/'products.csv')
    closed=set(read(PLAN/'c16.csv.gz').epic)
    assert len(x)==73 and len(c)==12 and len(z)==160
    assert not set(x.epic)&(set(c.epic)|closed)
    assert (x.campaigns=='5 18').all()and (x.c16_role=='reserved').all()
    assert (x.C16_sep>315.).all() and (x.campaigns_sep>315.).all()
    assert set(x.external_use)==set(c.external_use)=={'forbidden'}
    assert x.epic.is_unique and x.tid.is_unique and x.source_id.is_unique and c.epic.is_unique
    addr={(v.epic,v.campaign):v for v in z.itertuples()}
    assert len(addr)==len(z)and 16 not in set(z.campaign)
    parent=sample()
    for s in pd.concat([x,c],ignore_index=True).itertuples():
        assert parent[int(s.epic)].train==tuple(map(int,s.campaigns.split()))
        if s.role!='control':assert parent[int(s.epic)].test==(16,)
        for k in map(int,s.campaigns.split()):
            a=addr[s.epic,k]
            assert s.role==a.role
            assert len(a.processed)==len(a.sha256)==64 and a.url.endswith(f'ktwo{s.epic}-c{k:02d}_llc.fits')
    return x,c,addr,read(PLAN/'windows.csv')


def verify(h):
    if not __debug__:raise RuntimeError('Run with integrity assertions enabled.')
    b=(PLAN/'registration.json').read_bytes()
    if sha(b)!=h:raise RuntimeError('Independently recorded digest required.')
    q=json.loads(b)
    assert q['scope']==SCOPE
    for name,key in q['inputs'].items():
        if sha(Path(name).read_bytes())!=key:raise ValueError('Changed '+name)
    tables()
    print('Verified',h,len(q['inputs']),'inputs',flush=True)


def authorize(h,online=False):
    global OPEN
    verify(h)
    record=json.loads(AUTH.read_bytes())
    assert record['registration']==h and record['scope']==SCOPE and record['clearance']=='discovery'
    assert re.fullmatch(r'[0-9a-f]{40}',record['private_remote'])
    t=[datetime.datetime.fromisoformat(record[k].replace('Z','+00:00'))for k in ('verified_utc','released_utc')]
    assert t[0]<=t[1]<=datetime.datetime.now(datetime.timezone.utc)
    if not online:sys.addaudithook(offline)
    OPEN='restore'if online else 'offline'


def visit(epic,camp):
    if not OPEN:raise PermissionError('Discovery still closed')
    row=tables()[2][epic,camp]
    p=A/'pdc'/f'{epic}_c{camp}.npz'
    if p.is_file():
        b=p.read_bytes()
    elif OPEN=='restore':
        v=session().get(row.url,timeout=(12.,55.));v.raise_for_status()
        assert sha(v.content)==row.sha256
        b,_=extract(int(epic),camp,v.content)
        assert sha(b)==row.processed
        pin(p,b)
    else:raise FileNotFoundError(p)
    assert sha(b)==row.processed
    with np.load(io.BytesIO(b),allow_pickle=False)as q:
        a={k:q[k]for k in q.files}
    assert len(a['TIME'])==row.n
    return a


if __name__=='__main__':
    if sys.argv[2]=='--check':verify(sys.argv[1])
    else:
        assert sys.argv[2]in ('--restore','--offline')
        authorize(sys.argv[1],sys.argv[2]=='--restore')
        for e,c in tables()[2]:visit(e,c)
        print('All discovery products checked.')
