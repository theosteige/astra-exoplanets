"""Freeze a guarded subset of already censored K2SFF and explicitly named controls."""
from pathlib import Path
import csv,json,sys
import numpy as np
import pandas as pd
from acquire import product,sample,paths
from block19_catalog import A,BASE,DEST,PRE,D,read,emit,pin,sha,parent,preselect

CONTROL=(210693462,201912552,201367065,212154564,206209135,212072539,
         247887989,201465501,211579112,210897587,211331236,211916756)


def records():
    # Exact public photometry digests and time bounds from the old inventory.
    x=read(DEST/'candidates.csv.gz')
    a=x[x.pass_guard].copy()
    c=read(D/'precision/controls.csv')
    assert len(c)==12 and tuple(c.epic.astype(int))==CONTROL
    old=read(D/'inputs.csv')
    rows=[]
    for v in a.itertuples():
        e=int(v.epic);campaign=int(v.train)
        p=A/'blocked'/f'{e}_c{campaign}.txt.json'
        q=json.loads(p.read_bytes())
        assert q['epic']==e and q['code']==campaign and q['lock']==PRE
        assert q['sha256']==v.sha256 and q['raw_sha256']==v.raw_sha256_if_different
        assert q['n_excluded']==v.rows_withheld and q['url'].endswith(product(e,campaign))
        assert p.with_suffix('.gz').is_file()
        assert q['n_excluded']>=500 and q['n_train']>=100
        rows.append(dict(epic=e,campaign=campaign,role='discovery',sha256=q['sha256'],raw=q['raw_sha256'],
                     first=q['first'],left=q['first']+28.,right=q['first']+47.,retained=q['n_train'],
                     excluded=q['n_excluded'],url=q['url'],initial_utc=q['utc']))
    for v in c.itertuples():
        e=int(v.epic);campaign=int(v.train);train=sample()[e]
        assert e in CONTROL and train.control and campaign in train.train and campaign not in train.test
        assert all(p.is_file() for p in paths(e,campaign,'train'))
        k=old[(old.epic==v.epic)&(old.code==campaign)].iloc[0]
        assert k.rows_withheld==0 and pd.isna(k.raw_sha256_if_different)
        q=json.loads(paths(e,campaign,'train')[1].read_bytes())
        assert q['sha256']==k.sha256 and q['mode']=='train'
        rows.append(dict(epic=e,campaign=campaign,role='masked_control',sha256=k.sha256,raw=k.sha256,
                         url=q['url'],initial_utc=q['time']))
    emit(DEST/'receipts.csv',pd.DataFrame(rows))


def select():
    raw=parent()
    a=read(DEST/'potential.csv.gz')
    x=preselect()
    m=read(DEST/'candidates.csv.gz')
    z=read(DEST/'overlaps.csv.gz')
    meta=json.loads((DEST/'provenance.json').read_bytes())
    assert len(a)==4154 and len(m)==len(z)==len(x)==883
    assert list(x.epic)==list(m.epic)==list(z.epic)
    assert np.max(abs(x.limiting_r-m.limiting_r))<1.e-9
    assert set(m.epic)<=set(raw.loc[raw.kind=='blocked','epic'])
    near=z[[v for v in z if v.endswith('_arcsec')]].min(axis=1)
    dup=z[[v for v in z if v.endswith('_duplicate')]].any(axis=1)
    rejected=z[list(meta['guards'])].any(axis=1)
    ok=(~dup)&(~rejected)&(near>=315.+m['pad'])&m.prior.isna()&m.alternate_product.isna()&(m.two_min==0)
    assert (ok==m.pass_guard).all()
    y=m[ok].copy()
    assert len(y)==246 and set(y.test)=={'blocked'} and set(y.kind)=={'blocked'}
    assert not set(CONTROL).intersection(y.epic.astype(int))
    assert all(y[k].is_unique for k in ('tid','epic','Gaia','tm_name'))
    assert (y.n>=2).all()and (y.limiting_r<=2.).all()and (y.rows_withheld>=500).all()
    y['role']='censored_discovery';y['block']='reserved';y['external_use']='forbidden'
    cols='epic tid Gaia tm_name ra dec pmra pmdec ra16 dec16 train test role block external_use t r mass lum mag Tmag blend plx e_plx Kmag Jmag prv prg pmg pem dur_h depth1 k2_earth tess_earth limiting_r n sectors nearest pad'.split()
    emit(DEST/'sample.csv',y[cols])
    print('Selected',len(y),'SHA',sha((DEST/'sample.csv').read_bytes()),flush=True)
    print('Rocky',sum(y.limiting_r<=1.6),'3+',sum(y.n>=3),'4+',sum(y.n>=4),'nearest',min(y.nearest))
    print('Campaigns',y.train.value_counts().to_dict(),'withheld',int(y.rows_withheld.sum()),flush=True)


if __name__=='__main__':
    if '--receipts'in sys.argv:records()
    select()
