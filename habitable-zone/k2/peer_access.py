"""Static extension of the standing discovery authorization. Fail closed."""
from pathlib import Path
from functools import lru_cache
import datetime,json,re,sys
import numpy as np
import pandas as pd
import drift_access as dr
from drift_inventory import read,emit,sha
from drift_kernel import observables,CAD
from acquire import stamp

PLAN=Path('design/peer')
OUT=Path('findings/peer')
AUTH=OUT/'authorized.json'
PRE='f7fcfa4cfc62021440a61434965ebe5f141abd1250e134bc13e5b91e1fb9b1c5'
RELEASE='cda1fb89302f76fa5e167df5bc9427145898700718f907e61d89a0994ce3c52b'
SCOPE='Reanalyze 73 previous science pairs and 7 previous control visits on C5 and C18 only. No C16, no other products or time series.'
OPEN=False


def design():
    dr.verify(PRE)
    assert sha((dr.OUT/'release.json').read_bytes())==RELEASE
    assert not AUTH.exists()
    x,c,addr,z=dr.tables()
    c=c[c.campaigns.isin(['5','5 18'])]
    assert len(c)==5
    a=pd.concat([x,c],ignore_index=True)
    assert a.epic.nunique()==78
    old=z[z.epic.isin(a.epic)].copy()
    products=read(dr.PLAN/'products.csv')
    products=products[products.epic.isin(a.epic)].copy()
    assert len(products)==153 and set(products.campaign)=={5,18}
    # Apply both signs of the previously retained robust trials equally.
    clocks=read(dr.OUT/'correlated.csv')
    e=read(dr.OUT/'events.csv.gz')
    matches=clocks[['epic','sign','p','t','d','group']].rename(columns={'t':'first'})
    events=e[e['mode']=='main'].merge(matches,how='inner',on=['epic','sign','p','first','d'],validate='many_to_one')
    events=events.sort_values(['epic','campaign','tc'])
    assert len(matches)==263 and events.usable.sum()==clocks.n.sum()
    assert set(events.epic).issubset(set(x.epic))
    extra=pd.DataFrame(dict(epic=events.epic,source='drift_group_'+events.group.astype(str),
          period=np.nan,epoch=events.tc,duration=events.d,sign=events.sign,role='spent',default=np.nan))
    # Enlarge the public clock mask to five hours on either side for K2-345 b.
    m=(old.epic=='212088059')&(old.role=='catalog')
    old.loc[m,'duration']=np.maximum(old.loc[m,'duration'],(5./24.-.5*CAD)/.88)
    z=pd.concat([old,extra],ignore_index=True)
    inj=read(dr.OUT/'injections.csv')
    s=inj[['epic','tid','role','sign','radius','p','e','d','depth','status']].copy()
    assert len(s)==146 and set(s.epic)==set(x.epic)
    for table,df in [('sample',x),('controls',c),('products',products),('windows',z),('injections',s)]:
        emit(PLAN/(table+'.csv'),df.reset_index(drop=True))
    print('C5 and C18',len(a),len(products),len(z),len(events),events.sign.value_counts().to_dict())


@lru_cache()
def info():
    x=read(PLAN/'sample.csv')
    c=read(PLAN/'controls.csv')
    prod=read(PLAN/'products.csv')
    ex=read(PLAN/'windows.csv')
    a,b,ad,masks=dr.tables()
    assert x.epic.tolist()==a.epic.tolist()and c.epic.tolist()==b[b.campaigns.isin(['5','5 18'])].epic.tolist()
    assert set(x.external_use)==set(c.external_use)=={'forbidden'} and set(x.c16_role)=={'reserved'}
    keys={(e.epic,k)for e in list(x.itertuples())+list(c.itertuples())for k in map(int,e.campaigns.split())}
    assert len(prod)==len(keys)==153 and keys==set(zip(prod.epic,prod.campaign))and set(prod.campaign)=={5,18}
    for v in prod.itertuples():
        row=ad[v.epic,v.campaign]
        assert (row.sha256,row.processed)==(v.sha256,v.processed)
    return x,c,keys,ex


def check(digest):
    if not __debug__:raise RuntimeError('Use Python with assertions enabled')
    b=(PLAN/'registration.json').read_bytes()
    if sha(b)!=digest:raise RuntimeError('External digest required')
    p=json.loads(b)
    assert p['scope']==SCOPE and p['parent']==PRE and p['results']==RELEASE
    for path,h in p['inputs'].items():
        if sha(Path(path).read_bytes())!=h:raise RuntimeError('Changed '+path)
    info()
    print('Verified',digest,len(p['inputs']),'inputs',flush=True)


def authorize(digest):
    global OPEN
    check(digest)
    rec=json.loads(AUTH.read_bytes())
    assert rec['registration']==digest and rec['scope']==SCOPE
    assert re.fullmatch('[0-9a-f]{40}',rec['private_remote'])
    dates=[datetime.datetime.fromisoformat(rec[k].replace('Z','+00:00'))for k in ('verified_utc','released_utc')]
    assert dates[0]<=dates[1]<=datetime.datetime.now(datetime.timezone.utc)
    dr.authorize(PRE)
    OPEN=True


def observations(r):
    if not OPEN:raise PermissionError('Require separate authorization')
    _,_,keys,windows=info()
    m=list(windows[windows.epic==r.epic].itertuples())
    result={}
    for k in map(int,r.campaigns.split()):
        assert k in (5,18)and (r.epic,k)in keys
        result[k]=observables(r.epic,k,dr.visit(r.epic,k),m)
    return result


if __name__=='__main__':
    if sys.argv[1]=='design':design()
    else:check(sys.argv[1])
