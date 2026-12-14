"""Supplement the prior catalog snapshots with DR4 metadata only."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from drift_inventory import TMP,PLAN,D,read,emit,pin
import host_cones as cones
from reseed_plan import match,revised
from reseed_astrometry import collect

EXTRA=('212069861','212088059')


def assemble():
    for name in ('candidates','masks','c16'):
        p=TMP/(name+'.csv')
        pin(PLAN/(name+'.csv.gz'),__import__('gzip').compress(p.read_bytes(),compresslevel=6,mtime=0))
    pin(PLAN/'guard.json',(TMP/'guard.json').read_bytes())


def inputs():
    x=read(PLAN/'candidates.csv.gz')
    m=x.preselect&x.external_quiet&x['flags'].isna()&~x.known.fillna(False)&x.prior.isna()
    q=x[m|x.epic.isin(EXTRA)].copy()
    assert len(q)==125 and q.preselect.all()and not q.previously_released.any()
    return q.reset_index(drop=True)


def update(online=False):
    stars=inputs()
    a,b=collect(False)
    stars['ra']=stars.ra16;stars['dec']=stars.dec16
    new=stars[~stars.epic.isin(a.epic)].copy()
    assert len(new)==23
    cones.OUT=PLAN/'gaia'
    if online:cones.OUT.mkdir(parents=True,exist_ok=True)
    more=[]
    for i in range(0,len(new),cones.STEP):
        z=cones.get('rs',new.iloc[i:i+cones.STEP],i,online)
        print('New static batch',i,z.epic.nunique(),len(z),flush=True)
        more.append(z)
    cat=pd.concat([b[b.epic.isin(stars.epic)],*more],ignore_index=True)
    assert not cat.duplicated(['epic','source_id']).any()
    x=revised(match(stars,cat))
    x['exception']=x.epic.isin(EXTRA)
    print('Stellar',len(x),x.groupby('exception')[['resolved','stellar_ok','flux_ok','astrometry_ok','period_ok','selected']].sum(),flush=True)
    print('Extras',x[x.exception][['epic','prv','r','snr1','ruwe','ipd','nearest','selected']].round(3).to_string(index=False))
    return x


if __name__=='__main__':
    if '--assemble'in sys.argv:assemble()
    q=update('--retrieve'in sys.argv)
    if '--save'in sys.argv:emit(PLAN/'static.csv',q)
