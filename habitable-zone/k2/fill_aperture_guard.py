"""Static separation of the C5-only TPF plan from other campaign reservations."""
from pathlib import Path
import json,sys,math,hashlib
import numpy as np
import pandas as pd
from block19_catalog import emit,read
from fill_ensemble import heads,TARGET,A,D,sha
from imaged_access import save
from check_products import address
from K2fov import fields

PLAN=D/'fill_pixels'
TRIALS=[TARGET,'211331236','211916756']


def build():
    primary=read(D/'sample.csv')
    s=primary[primary.epic.isin(TRIALS)].copy()
    assert len(s)==3 and set(s.train)=={'5'} and set(s.test.dropna().astype(str))<={'18','18.0'}
    cat=read(D/'stellar.csv')
    print('stellar columns',cat.columns[:8].tolist())
    paths=[D/'sample.csv',*sorted(D.glob('*/sample.csv')),Path('../outer/kbridge/eligible.csv'),D/'host_inventory/census.csv.gz']
    paths=[p for p in paths if p.parent!=PLAN and p.parent.name not in ('everest','optics')]
    digests={};out=[]
    for p in paths:
        a=read(p)
        if 'ra16'in a:ra,de='ra16','dec16';epoch=2016.
        elif 'ra175'in a:ra,de='ra175','dec175';epoch=2017.5
        else:ra,de='ra','dec';epoch=2000.
        digests['k2/'+str(p) if '..' not in str(p)else str(p)[3:]]=sha(p.read_bytes())
        for e in TRIALS:
            x=s[s.epic==e].iloc[0]
            b=a[a.epic.ne(e)].dropna(subset=[ra,de])
            dx=np.radians(0.5*(b[ra].to_numpy()-x.ra));dy=np.radians(0.5*(b[de].to_numpy()-x.dec))
            distance=3600.*np.degrees(2*np.arcsin(np.sqrt(np.sin(dy)**2+
                np.cos(np.deg2rad(x.dec))*np.cos(np.deg2rad(b[de].to_numpy()))*np.sin(dx)**2)))
            pad=np.zeros(len(b))
            if 'pmra'in b and 'pmdec'in b:
                pad+=np.hypot(b.pmra.fillna(0).to_numpy(),b.pmdec.fillna(0).to_numpy())*abs(2015.4-epoch)/1.e3
            match=distance-pad
            for j in np.argsort(match)[:max(1,sum(match<=315.))]:
                q=b.iloc[j]
                if str(q.epic) in set(primary.epic):
                    c=primary[primary.epic==str(q.epic)].iloc[0]
                    spent='5' in c.train.split() and str(q.epic) in set(read(D/'inputs.csv').loc[lambda z:z.code.eq(5)].epic)
                else:spent=False
                out.append(dict(epic=e,source=str(p),distance=distance[j],pad=pad[j],lower=match[j],
                    neighbor=q.epic,other_train=q.get('train',''),other_test=q.get('test',''),spent=spent))
    v=pd.DataFrame(out)
    print(v[(v.lower<315.) | v.index.isin(v.groupby('epic').lower.idxmin())].sort_values('lower').to_string(index=False))
    emit(PLAN/'overlaps.csv',v)
    save(PLAN/'directions.json',digests)


if __name__=='__main__':build()
