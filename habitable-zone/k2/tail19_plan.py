"""Prioritize one previously unused K2 observation per target. Catalog metadata only."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from acquire import D,A,sha,stamp,product
from host_inventory import DEST as ROOT,table,KEYS,pin
from latek_candidates import sph
from check_products import address
from singlefold_catalog import visits
from nearby_catalog import guard
from precision_catalog import TIMES

DEST=D/'tail19'
SPECIAL={205530323:2,204414551:15}
CONTROLS={206209135:3,211331236:5,211579112:5,211916756:5}
COORD=('epic','tid','Gaia','ra','dec')
MARGIN=300.


def store(name,z):
    pin(DEST/(name+'.csv'),z.to_csv(index=False,float_format='%.14g',lineterminator='\n').encode())


def geometry(z):
    # The position in TIC here is J2000. This supplements the earlier
    # multi-epoch mask and does not decrease any distance threshold.
    z=z.copy()
    motion=np.hypot(z.pmra.fillna(0.),z.pmdec.fillna(0.))/1000.
    z['pad']=np.where(z.pmra.notna()&z.pmdec.notna(),28.*motion,20.)
    z['ra16']=z.ra+16.*z.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(z.dec)))
    z['dec16']=z.dec+16.*z.pmdec.fillna(0.)/3.6e6
    return z


def select():
    x=pd.read_csv(ROOT/'assessed.csv.gz',dtype={'epic':str,'tid':str,'Gaia':str})
    y=pd.read_csv(ROOT/'refreshed_masks.csv.gz',dtype={'epic':str})
    assert x.epic.is_unique and y.epic.is_unique and set(x.epic)==set(y.epic)
    x=geometry(x)
    y=y.set_index('epic').loc[list(x.epic)]
    implied=[k for k in y if k.endswith('_arcsec')]
    zmin=y[implied].min(axis=1)
    x['guard_min']=zmin.to_numpy()
    x['pad_ok']=x.guard_min>=(315.+x['pad'])
    keep=x.disjoint&x.pad_ok
    single=(x.cohort=='C19')&(x.campaigns=='12 19')&(x.prv<=45.)&(x.snr1>1.2)&(x.r<=.56)&x.prior.isna()
    special=x.epic.astype(int).isin(SPECIAL)
    x['scope']=np.where(special,'directed','repeat')
    x['priority']=np.where(special,1.e4,x.snr1*np.sqrt(7.23/x.prg))
    x=x[keep&(single|special)].copy()
    x=x.sort_values(['priority','epic'],ascending=[False,True]).reset_index(drop=True)
    assert set(x[x.scope=='directed'].epic.astype(int))==set(SPECIAL)
    xyz=sph(x,'ra','dec');used=[];flags=[]
    for i,v in x.iterrows():
        if used:
            dist=np.rad2deg(2.*np.arcsin(np.minimum(1.,np.linalg.norm(xyz[used]-xyz[i],axis=1)/2.)))*3600.
            deltas=dist-x['pad'].iloc[used].to_numpy()-v['pad']
            j=int(np.argmin(deltas));near=x.epic.iloc[used[j]]
            d=dist[j];lower=deltas[j]
        else:near='';d=lower=1.e6
        duplicates=[x[k].iloc[used].eq(v[k]).any()for k in ('tid','Gaia','tm_name')if pd.notna(v[k])]
        passed=lower>=315. and not any(duplicates)
        flags.append(dict(epic=v.epic,nearest=near,dist=d,lower=lower,eligible=passed))
        if passed:used.append(i)
    z=x.iloc[used].reset_index(drop=True)
    assert z.epic.is_unique and z.tid.is_unique
    assert set(z[z.scope=='directed'].epic.astype(int))==set(SPECIAL)
    z['train']=[SPECIAL.get(int(e),12)for e in z.epic]
    z['test']=np.where(z.scope=='repeat','19','external')
    z['external_use']='forbidden'
    z['role']='discovery'
    return z,pd.DataFrame(flags)


def quality(z,paths=True):
    # Enumerate names only. No archive measurements are read.
    if paths:
        strings=[str(p.relative_to(A))for p in A.rglob('*')]
        for e in z.epic:
            assert not any(e in k for k in strings),e
    assert not z.overlap.any()and z.disjoint.all() and z.pad_ok.all()
    assert (z.guard_min>=315.+z['pad']).all()
    assert (z.test=='19').sum()==len(z)-len(SPECIAL)
    assert not z.tid.isin(['248342667','175264879','178927572','422287868']).any()


def plan():
    z,f=select()
    quality(z)
    DEST.mkdir(exist_ok=True,parents=True)
    store('sample',z);store('peers',f)
    targets=[]
    for r in z.itertuples():
        e=int(r.epic)
        targets.append(dict(epic=e,campaign=r.train,role='discovery',FCOR=address(e,r.train,'ever'),
                            SFF='https://archive.stsci.edu/hlsps/'+product(e,r.train)))
    a=pd.read_csv(D/'everest/receipts.csv');b=pd.read_csv(D/'inputs.csv')
    for e,c in CONTROLS.items():
        q=a[(a.epic==e)&(a.camp==c)]
        u=b[(b.epic==e)&(b.code==c)]
        assert len(q)==len(u)==1 and q.status.item()=='available'
        targets.append(dict(epic=e,campaign=c,role='known_control',FCOR=address(e,c,'ever'),
                            SFF='https://archive.stsci.edu/hlsps/'+product(e,c),
                            fcor_sha=q.sha256.item(),sff_sha=u.iloc[0,2]))
    store('products',pd.DataFrame(targets))
    print('Planned',len(z),'of',len(f),'minimum guard',z.guard_min.min(),
          'minimum peer',f[f.eligible].lower.min(),flush=True)
    print(z[['epic','tid','scope','prv','t','r','snr1','footprints','two_min']].head(14).round(3).to_string(index=False))
    print('TESS sectors, geometric count',z.footprints.value_counts().to_dict())


if __name__=='__main__':plan()
