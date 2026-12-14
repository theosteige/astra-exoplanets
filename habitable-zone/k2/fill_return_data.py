"""Hash-gated, strictly spent comparisons only. There is no candidate reader."""
from pathlib import Path
from types import SimpleNamespace as NS
import sys,json,gzip,io
import numpy as np
from fill_pixels_access import authorize
from fill_return_catalog import PLAN,OUT,A,D,EP,CTRL,sha,read,emit,sample
from fill_roll import CAD
from search import series
from pdc import PLAN as PDC
from acquire import LOCK

CONTROL_HASH='46d5c58f948de3a2eb80688e4a125ca1877377ffc0cdf9981bd2deff5d854a1f'
KNOWN_SHA='c9bfe2ebbac0fd356659805a04ac1c90430a1792c25b0ff01753a0bc055b0579'
KNOWN_NPZ='cb2b8b73227381ac1590e013e0aca6e74cbc62a7dccc35ea8a1af25946558713'


def roster():
    f=PLAN/'control_stars.csv'
    assert sha(f.read_bytes())==CONTROL_HASH
    q=read(f)
    assert len(q)==100 and q.epic.is_unique
    assert (q.separation>11700.).all()and (q.pair_prior>315.).all()and(q.channel!=53).all()
    assert set(q.role)=={'spent_comparison'} and not {str(EP),CTRL}.intersection(q.epic)
    assert all(sample()[int(e)].train==(5,18) for e in q.epic)
    assert set(q['sub']).issubset({'everest_light','everest2'})
    return {x.epic:x for x in q.itertuples()}


def known():
    x,=read(D/'fill'/'k2.csv').loc[lambda q:q.epic.eq(CTRL)].itertuples()
    assert x.campaign==5 and x.role=='known' and sample()[int(CTRL)].train==(5,) and x.folder=='everest_light'
    return NS(epic=CTRL,pdc=KNOWN_SHA,p_npz=KNOWN_NPZ,sff=x.SFF,ev=x.FCOR,e_npz=x.FCOR_npz,
              sub=x.folder,channel=15,role='positive')


def checked(path,digest):
    b=path.read_bytes()
    assert sha(b)==digest
    with np.load(io.BytesIO(b),allow_pickle=False)as v:
        return {k:np.array(v[k],dtype=float)for k in v.files}


def control(epic):
    if epic==CTRL:
        r=known();camp=5
    else:
        r=roster()[epic];camp=18
    assert int(epic)!=EP and camp in sample()[int(epic)].train and camp not in sample()[int(epic)].test
    p=A/'pdc'/f'{epic}_c{camp}.npz'
    m=json.loads(p.with_suffix('.json').read_bytes())
    assert m['channel']==r.channel and m['sha256']==r.pdc and m['lock']==PDC and m['npz']==r.p_npz
    y=checked(p,r.p_npz)
    p=A/r.sub/f'{epic}_{camp}.npz'
    h=json.loads(p.with_suffix('.json').read_bytes())
    assert h['sha256']==r.ev and h['npz']==r.e_npz
    v=checked(p,r.e_npz)
    p=A/'train'/f'{epic}_c{camp}.txt.gz'
    s=json.loads(p.with_suffix('.json').read_bytes())
    assert s['mode']=='train'and s['sha256']==r.sff and s['lock']==LOCK
    assert all(str(f['epic'])==epic and f['camp']==camp for f in (s,h,m))
    b=gzip.decompress(p.read_bytes());assert sha(b)==r.sff
    return align(y,v,b,epic,camp,r.channel)


def align(y,v,b,epic,camp,channel):
    u=y['TIME'].astype(float)
    x,w=series(b)
    finite=np.flatnonzero(np.isfinite(u))
    assert np.min(np.diff(u[finite]))>.95*CAD
    def match(t,flux):
        j=np.searchsorted(u[finite],t)
        l=finite[np.maximum(0,j-1)]
        r=finite[np.minimum(j,len(finite)-1)]
        k=np.where(abs(u[l]-t)<abs(u[r]-t),l,r)
        near=abs(u[k]-t)<.00025
        # K2SFF may differ by a few rounded timestamps or include a time
        # removed entirely from the official product. Never interpolate.
        assert np.mean(near)>.97 and np.all(np.diff(k[near])>0)
        f=np.full(len(u),np.nan);f[k[near]]=flux[near]
        return f
    y['fcor']=match(v['t'],v['f'])
    y['everest_quality']=match(v['t'],v['q'])
    y['sff']=match(x,w+1.e6)
    ok=(y['SAP_QUALITY']==0)&np.isfinite(u)
    fqual=np.nan_to_num(y['everest_quality']).astype(int)
    y['fcor'][(fqual&(1130799|2048|8192|4194304))!=0]=np.nan
    if camp==18:assert 3416.<np.nanmin(u)<3428.<np.nanmax(u)<3472.
    if camp==5:assert 2306.<np.nanmin(u)<2315.<np.nanmax(u)<2383.
    return NS(epic=epic,camp=camp,channel=channel,t=u,keep=ok,xy=np.column_stack((y['POS_CORR1'],y['POS_CORR2'])),
              sap=y['SAP_FLUX'],pdc=y['PDCSAP_FLUX'],fc=y['fcor'],sf=y['sff'],evq=fqual,
              flag=y['SAP_QUALITY'],cent=np.column_stack((y['MOM_CENTR1'],y['MOM_CENTR2'])))


def inventory():
    x=roster()
    rows=[]
    for e in [CTRL,*x.keys()]:
        a=control(e)
        rows.append(dict(epic=e,campaign=a.camp,channel=a.channel,n_all=len(a.t),n_clean=a.keep.sum(),
            start=np.nanmin(a.t),end=np.nanmax(a.t),**{'count_'+k:np.sum(a.keep&np.isfinite(getattr(a,k)))for k in ('sap','pdc','fc','sf')}))
    import pandas as pd
    f=pd.DataFrame(rows)
    emit(PLAN/'comparison_receipts.csv',f)
    print(f[['campaign','n_clean','count_sap','count_fc','count_sf','count_pdc']].describe().round(2))


if __name__=='__main__':
    authorize(sys.argv[1])
    inventory()
