"""Fixed, individually enumerable discovery roster and archival paths."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from acquire import A,D,sha,product
from check_products import address
from everest_prefix import url
from nearby_catalog import pin
from block19_catalog import read
from serendip_sources import verify,RUN
from serendip_power import DATES
from imaged_power import bkjd

CONTROL={201465501:1,206209135:3,210693462:4,211579112:5,211331236:5}
HOSTS={201465501:('K2-9 b',),206209135:('K2-72 e',),210693462:('K2-288 B b',),
       211579112:('K2-332 b',),211331236:('K2-117 b','K2-117 c')}
CALENDAR=dict(DATES)
CALENDAR.update({1:('20140530','20140821'),3:('20141114','20150203')})

def write(name,df):
    pin(RUN/(name+'.csv'),df.to_csv(index=False,lineterminator='\n',float_format='%.14g').encode())


def loc(e,c):
    return dict(FCOR=url(e,c),SFF='https://archive.stsci.edu/hlsps/'+product(e,c),
                PDC=address(e,c,'mast'))


def cached(e,c):
    return dict(FCOR=A/f'everest_light/{e}_{c}.npz',PDC=A/f'pdc/{e}_c{c}.npz',
                SFF=A/f'train/{e}_c{c}.txt.gz')


def plan():
    q=verify();x=q[q.high|q.secondary].copy()
    assert len(x)==27 and x.epic.is_unique and x.tid.is_unique and x.source_id.is_unique
    assert not set(x.epic.astype(int))&set(CONTROL)
    x['tier']=np.where(x.high,'priority',np.where(x.primary,'lower_yield','long_period'))
    x['role']='discovery';x['later']='reserved';x['external_use']='forbidden'
    x['ra']=x.ra00;x['dec']=x.dec00
    x['snr1']=x.depth1*(.7*x.dur_h/.49)**.5/x.k_fcor
    names='epic tid Gaia source_id tm_name ra dec ra16 dec16 pmra pmdec G mag tm t mass r lum prv prg pmg pem dur_h blend k_fcor snr1 nearest min_dg plx eplx ruwe train test tier role later external_use pair16 pair25 single25 nearest_guard'.split()
    x=x[names].sort_values('epic')
    control=read(D/'everest/sample.csv')
    control=control[control.epic.astype(int).isin(CONTROL)].copy()
    control['role']='positive_control';control['later']='forbidden';control['external_use']='forbidden'
    control['tier']='known';control['train']=control.train.astype(int)
    assert len(control)==5
    h=read(D/'history.csv')
    h=h[h.epic.astype(int).isin(CONTROL)&h.default_flag.eq(1)].copy()
    assert len(h)==9 and h.pl_tranmid.notna().all()
    h['mask']=[r.pl_name not in HOSTS[int(r.epic)]for r in h.itertuples()]
    h['epoch_bkjd']=h.pl_tranmid-2454833.
    h['duration_d']=[(r.pl_trandur if np.isfinite(r.pl_trandur)else .84*t.dur_h*(r.pl_orbper/t.prg)**(1./3.))/24.
        for r in h.itertuples()for t in control[control.epic==r.epic].itertuples()]
    assert h['mask'].sum()==3
    e0=pd.read_csv(D/'everest/receipts.csv').set_index(['epic','camp'])
    e1=pd.read_csv(D/'pdc_inputs.csv').set_index(['epic','code'])
    e2=pd.read_csv(D/'inputs.csv').set_index(['epic','code'])
    products=[]
    for star in [*control.itertuples(),*x.itertuples()]:
        e,c=int(star.epic),int(star.train)
        assert c in CALENDAR
        lo,hi=map(bkjd,CALENDAR[c])
        row=dict(epic=e,tid=star.tid,campaign=c,role=star.role,lower_bkjd=lo-2.,upper_bkjd=hi+2.,**loc(e,c))
        if e in CONTROL:
            assert c==CONTROL[e]
            for tag,original in [('FCOR',e0),('PDC',e1),('SFF',e2)]:
                p=cached(e,c)[tag];meta=json.loads(p.with_suffix('.json').read_bytes())
                receipt=original.loc[(e,c)]
                assert meta['sha256']==receipt.sha256 and len(receipt.sha256)==64 and meta['url']==row[tag]
                assert meta['epic']==e and meta['camp']==c
                row[tag+'_hash']=receipt.sha256
                if tag!='SFF':row[tag+'_npz']=meta['npz']
        else:
            assert star.role=='discovery'and int(star.test)>c and not any(p.exists()for p in cached(e,c).values())
        products.append(row)
    write('sample',x);write('known',control);write('clocks',h);write('products',pd.DataFrame(products))
    print(x.groupby(['tier','train','test']).size())
    print(sha((RUN/'sample.csv').read_bytes()),sha((RUN/'products.csv').read_bytes()))

if __name__=='__main__':plan()
