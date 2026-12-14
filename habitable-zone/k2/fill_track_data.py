"""A third, distinct C18 comparison study of segments without maneuvers."""
from pathlib import Path
import sys,io,gzip,json,re,datetime
from functools import lru_cache
from types import SimpleNamespace as NS
import numpy as np
import pandas as pd
from fill_track_sample import (PLAN,OUT,PRIOR,FIRST,D,A,EP,PDC_LOCK,LOCK,sha,stamp,sample,read,emit,save,
                               SCOPE,offline,controls,roster,distance)
from fill_return_data import checked
from search import CAD,series
from fill_orbit import GRID,DSTEP
from fill_return_score import clock
from relay_power import interval

HISTORY=D/'history.csv'
REG=PLAN/'registration.json'
SEAL=PLAN/'seal.json'
PERMIT=OUT/'authorized.json'
SAMPLE='627332113305f792d237e4f5e7ef56dc7584a5e6a61a62f0ee0c09f638e6eaa5'
POS=('212154564','212072539')
SEED=211407372079
ACTIVE=None


def positive():
    q=read(PLAN/'sample.csv')
    assert sha((PLAN/'sample.csv').read_bytes())==SAMPLE
    u=read(D/'sample.csv')
    v=u[u.epic.isin(set(q.epic)|set(roster())|set(controls())|{str(EP),'211331236'})]
    assert len(v)==279
    p=read(D/'pdc_inputs.csv')
    s=read(D/'inputs.csv')
    new=[]
    for e in POS:
        row,=u[u.epic.eq(e)].itertuples()
        assert row.known and sample()[int(e)].train==(5,18)
        j,=p[p.epic.eq(e)&p.code.eq(18)].itertuples()
        k,=s[s.epic.eq(e)&s.code.eq(18)].itertuples()
        m=json.loads((A/'pdc'/f'{e}_c18.json').read_bytes())
        h=json.loads((A/'train'/f'{e}_c18.txt.json').read_bytes())
        assert m['sha256']==j.sha256 and m['lock']==PDC_LOCK and m['channel']==j.channel
        assert h['sha256']==k.sha256 and h['lock']==LOCK and h['mode']=='train'
        assert all(int(t['camp'])==18 and str(t['epic'])==e for t in (m,h))
        dist=distance(v.ra.values,v.dec.values,row.ra,row.dec)
        assert min(dist)>1100.
        new.append(dict(epic=e,tid=row.tid,ra=row.ra,dec=row.dec,mag=row.mag,teff=row.t,channel=m['channel'],
            pair=np.min(dist),role='planet',campaign=18,pdc=m['sha256'],p_npz=m['npz'],p_url=m['url'],
            sff=h['sha256'],s_url=h['url'],utc=m['utc']))
    emit(PLAN/'positive.csv',pd.DataFrame(new))
    h=read(HISTORY)
    t=h[h.epic.isin(POS)&h.default_flag.eq(1)]
    assert set(t.pl_name)=={'K2-124 b','K2-343 b','K2-343 c'}
    emit(PLAN/'known.csv',t)
    # Three epochs per star. Each is a separate injected campaign.
    rng=np.random.default_rng(SEED)
    (lo,hi),=interval(18)
    j=np.flatnonzero((GRID>lo)&(GRID<hi))
    h=clock()[j]
    n=3*len(q)
    l=rng.choice(j,p=h/h.sum(),size=n)
    t=pd.DataFrame(dict(epic=np.repeat(q.epic.to_numpy(),3),number=np.tile([0,1,2],len(q)),
           index=l,t0=GRID[l]+rng.uniform(-.5*DSTEP,.5*DSTEP,n),depth=2330.))
    emit(PLAN/'injections.csv',t)


@lru_cache()
def sample_records():
    q=read(PLAN/'sample.csv')
    r=read(PLAN/'positive.csv')
    assert sha((PLAN/'sample.csv').read_bytes())==SAMPLE and len(q)==77 and q.epic.is_unique
    assert set(q.role)=={'track_calibration'}and(q.pair>360).all()and(q.sep>12000.).all()
    assert len(r)==2 and set(r.epic)==set(POS)and(r.pair>1100.).all()
    rows=[*q.itertuples(),*r.itertuples()]
    assert {k.epic for k in rows}.isdisjoint({str(EP),'211331236'}|set(roster())|set(controls()))
    assert all(k.campaign==18 and k.channel!=53 and sample()[int(k.epic)].train==(5,18)for k in rows)
    return {k.epic:k for k in rows}


def validate(digest):
    if not __debug__:raise RuntimeError('Standard Python required')
    assert sha(REG.read_bytes())==digest==json.loads(SEAL.read_bytes())['registration_sha256']
    x=json.loads(REG.read_bytes())
    assert x['scope']==SCOPE and x['campaign']==18
    for p,h in x['inputs'].items():
        if sha(Path(p).read_bytes())!=h:raise RuntimeError('Changed input '+p)
    assert x['epic']==list(sample_records()) and len(x['epic'])==79
    assert set(read(PLAN/'injections.csv').epic)==set(x['epic'])-set(POS)
    print('Verified third comparison plan',digest,len(x['inputs']),flush=True)


def authorize(digest):
    global ACTIVE
    validate(digest)
    m=json.loads(PERMIT.read_bytes())
    assert m['registration']==digest and m['clearance']=='comparisons'and m['scope']==SCOPE
    assert re.fullmatch('[0-9a-f]{40}',m['private_remote'])
    t=[datetime.datetime.fromisoformat(m[k].replace('Z','+00:00'))for k in ('verified_utc','released_utc','opened_utc')]
    assert t[0]<=t[1]<=t[2]<=datetime.datetime.now(datetime.timezone.utc)
    sys.addaudithook(offline)
    ACTIVE=digest


def arrange(y,b,epic,channel):
    t=y['TIME'].astype(float)
    good=np.flatnonzero(np.isfinite(t))
    assert np.min(np.diff(t[good]))>.95*CAD and 3416.<np.nanmin(t)<3428.<np.nanmax(t)<3472.
    u,w=series(b)
    j=np.searchsorted(t[good],u)
    l=good[np.maximum(0,j-1)];r=good[np.minimum(j,len(good)-1)]
    k=np.where(abs(t[l]-u)<abs(t[r]-u),l,r)
    near=abs(t[k]-u)<.00025
    assert np.mean(near)>.97 and np.all(np.diff(k[near])>0)
    sf=np.full(len(t),np.nan);sf[k[near]]=w[near]+1.e6
    return NS(epic=epic,channel=channel,t=t,sap=y['SAP_FLUX'],sf=sf,pdc=y['PDCSAP_FLUX'],
              xy=np.column_stack([y['POS_CORR1'],y['POS_CORR2']]),flag=y['SAP_QUALITY'].astype(int))


def source(epic):
    assert ACTIVE and str(epic)!=str(EP)and epic in sample_records()
    r=sample_records()[epic]
    p=A/'pdc'/f'{epic}_c18.npz'
    m=json.loads(p.with_suffix('.json').read_bytes())
    assert m['channel']==r.channel and m['sha256']==r.pdc and m['lock']==PDC_LOCK and m['npz']==r.p_npz
    y=checked(p,r.p_npz)
    p=A/'train'/f'{epic}_c18.txt.gz'
    s=json.loads(p.with_suffix('.json').read_bytes())
    assert s['mode']=='train'and s['sha256']==r.sff and s['lock']==LOCK
    assert all(str(f['epic'])==epic and f['camp']==18 for f in (s,m))
    b=gzip.decompress(p.read_bytes());assert sha(b)==r.sff
    return arrange(y,b,epic,r.channel)


if __name__=='__main__':
    if sys.argv[1]=='--plan':
        sys.addaudithook(offline)
        positive()
    elif sys.argv[1]=='--check':validate(sys.argv[2])
