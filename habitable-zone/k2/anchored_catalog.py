"""Restrict this exploratory shape challenge to previously examined K2 data."""
from pathlib import Path
import json,csv,sys
import pandas as pd
import numpy as np
from types import SimpleNamespace as NS
from functools import lru_cache
from deep_catalog import R,F,sha,authorize,open_one,assignments,roster
from deep_report import KEY,checkfile
from nearby_catalog import pin
from block19_catalog import emit
from acquire import D,stamp
G=D/'anchored'
O=Path('findings/anchored')
PRIOR='56477c2a00488aab4ebd8a624fc3b5e168187715deed7548f5b1473b2e6bca0b'
FOCAL={211401870:1,212005981:2}
CONTROL={211331236,211579112,211916756}
ALL=set(FOCAL)|CONTROL
ACTIVE=None
def trial_table():
    a=pd.read_csv(F/'tests.csv.gz');x=a[a.epic.isin(FOCAL)].copy()
    assert len(x)==24 and x.groupby(['epic','sign']).size().eq(6).all()
    b=pd.read_csv(F/'controls.csv');assert set(b.epic)==CONTROL and len(b)==4
    rows=[]
    for q in x.itertuples():
        role='primary'if q.sign==1 and q.rank==FOCAL[q.epic]else 'other'
        k=f'{q.epic}_{"dip"if q.sign>0 else "rise"}{q.rank}'
        rows.append(dict(key=k,epic=q.epic,role=role,rank=q.rank,sign=q.sign,period=q.period,epoch=q.epoch,duration=q.duration,old=q.combined,screen=bool(q.screen),depth=q.protected_depth))
    for q in b.itertuples():
        rows.append(dict(key=q.planet.replace(' ','_'),epic=q.epic,role='control',rank=q.dip_rank,sign=1,
                         period=q.period,epoch=q.epoch,duration=q.duration,old=q.z,screen=False,depth=q.depth))
    return pd.DataFrame(rows)
def campaigns():
    a=pd.read_csv(R/'products.csv')
    x=a[a.campaign.isin([5,18])].copy()
    assert x.groupby('campaign').size().to_dict()=={5:75,18:32}
    assert set(x[x.role.eq('positive_control')].epic)==CONTROL
    sat=pd.read_csv('design/pdc_inputs.csv').rename(columns={'code':'campaign'})
    x=x.merge(sat[['epic','campaign','channel']],on=['epic','campaign'],how='left',validate='one_to_one')
    sky=pd.concat([pd.read_csv(R/p)[['epic','ra','dec','pmra','pmdec']]for p in ('sample.csv','controls.csv')],ignore_index=True)
    x=x.merge(sky,on='epic',validate='many_to_one')
    x['use']=np.where(x.epic.isin(FOCAL),'primary',np.where(x.epic.isin(CONTROL),'control','field'))
    assert len(x)==107 and len(x.epic.unique())==75 and x[x['use'].eq('field')].epic.nunique()==70
    return x
def comparison():
    a=campaigns()
    rows=[]
    for t in a[a.epic.isin(ALL)].itertuples():
        for r in a[(a.campaign==t.campaign)&~a.epic.isin(ALL)].itertuples():
            # Geometry-only peer guard. Positions are approximately J2000.
            delta=np.deg2rad((r.dec-t.dec)/2);alpha=np.deg2rad((r.ra-t.ra)/2)
            c=np.sin(delta)**2+np.cos(np.deg2rad(t.dec))*np.cos(np.deg2rad(r.dec))*np.sin(alpha)**2
            sep=np.rad2deg(2.*np.arcsin(np.sqrt(c)))*3600.
            pad=np.nan_to_num(np.hypot(r.pmra,r.pmdec)+np.hypot(t.pmra,t.pmdec),nan=1200.)*.020
            rows.append(dict(target=t.epic,campaign=t.campaign,epic=r.epic,sep_arcsec=sep,minimum=360.+pad,chosen=sep>360.+pad,
                             same_channel=bool(t.channel==r.channel),present=not pd.isna(r.channel)))
    x=pd.DataFrame(rows);assert x[x.chosen].groupby(['target','campaign']).size().min()>=20
    return x
def prepare():
    assert sha((F/'sha256.json').read_bytes())==PRIOR
    checkfile('sha256.json')
    for name,x in [('products',campaigns()),('comparisons',comparison()),('clocks',trial_table())]:emit(G/(name+'.csv'),x)
@lru_cache()
def permitted():
    return {(int(r['epic']),int(r['campaign']))for r in csv.DictReader((G/'products.csv').open())}
def read(epic,c):
    if ACTIVE is None or (epic,c)not in permitted():raise RuntimeError('Out of discovery scope')
    return open_one(epic,c)
def verify(lock):
    global ACTIVE
    assert __debug__ and sha((F/'sha256.json').read_bytes())==PRIOR
    auth=(G/'registration.json').read_bytes()
    if not __debug__ or sha(auth)!=lock:raise RuntimeError('Wrong diagnostic digest')
    assert json.loads((G/'seal.json').read_bytes())['registration_sha256']==lock
    authorize(KEY)
    for p,h in json.loads(auth)['inputs'].items():assert sha(Path(p).read_bytes())==h,p
    prepare()
    a=pd.read_csv(G/'products.csv')
    want={(int(q.epic),int(q.campaign))for q in a.itertuples()}
    assert want==permitted()=={(e,c)for e,c in assignments()if c in(5,18)}
    assert all(c in roster()[e].train and c not in roster()[e].test for e,c in want)
    ACTIVE=lock
    blocked=0
    for e in roster():
        for c in range(1,20):
            if (e,c)in want:continue
            try:read(e,c)
            except RuntimeError as exc:
                assert str(exc)=='Out of discovery scope';blocked+=1
            else:raise RuntimeError('Access error')
    assert blocked==2021
    print('107 prior D pairs on 75 stars,',blocked,'blocked requests. Verified',lock)
