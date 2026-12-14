"""Catalogs and receipt metadata only. Never open TESS photometry or ranks."""
from pathlib import Path
import json,gzip,sys,hashlib
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
import re

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def sky(x,y):
    a=np.deg2rad(np.asarray(x,dtype=float));b=np.deg2rad(np.asarray(y,dtype=float))
    return np.column_stack((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)))
AGES=np.array([1998.5,2000,2016,2017.5,2022.5,2027,2029])-2016.
def moved(q):
    a=q.ra16.to_numpy(float);b=q.dec16.to_numpy(float)
    da=q.pmra.fillna(0).to_numpy(float)/3.6e6/np.cos(np.deg2rad(b));db=q.pmdec.fillna(0).to_numpy(float)/3.6e6
    return np.stack([sky(a+k*da,b+k*db)for k in AGES],axis=0)
D=Path('tmp/left');par=Path('..');pre=Path(sys.argv[1])
d=pd.read_csv(D/'directions.csv',dtype={'Gaia':str})
ids=set(d.tid);catalog={};near={};BASE=par/'survey'
def reg(k,p):
    catalog[k]=sha(p);return p
x=d[['epic','tid','Gaia','ra16','dec16','pmra','pmdec']].copy()
a=moved(x)
for key,p in [('survey',BASE/'stars.csv'),('hybrid',BASE/'hybrid/stars.csv.gz'),('wide',par/'ttv/wide/identity.csv')]:
    f=pd.read_csv(reg(key,p),usecols=['tic' if key!='wide'else 'TIC','source_id','ra16','dec16','pmra','pmdec'],dtype={'source_id':str})
    f=f.rename(columns={'TIC':'tic'})
    du=f[f.tic.isin(ids)].copy()
    for row in du.itertuples():
        o=x[x.tid==row.tic].iloc[0]
        offset=3600.*np.hypot((row.ra16-o.ra16)*np.cos(np.deg2rad(o.dec16)),row.dec16-o.dec16)
        assert int(row.tic)in ids and offset<.01
        if row.source_id!=o.Gaia:
            assert o.epic==246105804 and o.Gaia=='2440030539299472512' and row.source_id=='2440030539299774848'
            assert np.hypot(row.pmra-o.pmra,row.pmdec-o.pmdec)<1.0
            hdr=pd.read_csv(p,usecols=['tic','name_2mass'],dtype=str)
            assert hdr[hdr.tic==str(o.tid)].iloc[0].name_2mass=='23363169-0700471'
        x.loc[x.tid==row.tic,'dr3_id']=row.source_id
        x.loc[x.tid==row.tic,'dr2_to_dr3']=offset
    keep=f[~f.tic.isin(ids)]
    assert not set(x.Gaia)&set(keep.source_id)
    b=moved(keep)
    k=cKDTree(b.reshape((-1,3)))
    dist,ix=k.query(a.reshape((-1,3)),workers=1)
    margin=np.rad2deg(2*np.arcsin(np.minimum(dist/2.,1.)))*3600
    x[key+'_other_arcsec']=margin.reshape((len(AGES),len(x))).min(axis=0)
    x[key+'_self']=x.tid.isin(set(du.tic))
    print(key,len(du),x[key+'_other_arcsec'].min())
records=[]
for p in sorted((BASE/'receipts').glob('discovery_*.jsonl.gz')):
    reg(p.name,p)
    with gzip.open(p,'rb')as f:
        for line in f:
            m=re.search(rb'"tic"\s*:\s*(\d+)',line[:85])
            assert m
            if int(m[1]) not in ids:continue
            q=json.loads(line);tic=int(q['tic']);typ=q['typ']
            entries=q['m']['records']if typ=='ffi'else q['m']
            for entry in entries:
                assert int(entry['TICID'])==tic
                records.append(dict(tid=tic,sector=int(entry['SECTOR']),product=typ,role='reported discovery receipt',
                    file=p.name,raw_sha256=entry.get('sha256',''),utc=entry.get('utc','')))
entries=pd.DataFrame(records)
print('receipts',len(entries),entries.tid.nunique())
entries.to_csv(D/'prior_tess_receipts.csv',index=False)
history=[]
for key,path in [('spoc',BASE/'visits.csv.gz'),('ffi',BASE/'hybrid/visits.csv.gz')]:
    f=pd.read_csv(reg('visits_'+key,path),usecols=['tic','sector','reserved'])
    f=f[f.tic.isin(ids)]
    for v in f.itertuples():
        match=entries[(entries.tid==v.tic)&(entries.sector==v.sector)&entries['product'].eq(key)]
        assert not (v.reserved and len(match)>0)
        history.append(dict(tid=v.tic,sector=v.sector,product=key,role='reserved' if v.reserved else 'discovery',receipt_count=len(match),source='visits'))
for k,path in [('survey',BASE/'stars.csv'),('hybrid',BASE/'hybrid/stars.csv.gz')]:
    y=pd.read_csv(path,dtype=str)
    y=y[y.tic.astype(int).isin(ids)]
    for row in y.itertuples():
        tid=int(row.tic);sectors=set(map(int,row.sectors.split()))if pd.notna(row.sectors)else set()
        reserve=set(map(int,row.reserve.split()))if pd.notna(row.reserve)else set()
        for sector in sorted(sectors):
            role='reserved'if sector in reserve else'discovery'
            history.append(dict(tid=tid,sector=sector,product='spoc',role=role,receipt_count=0,source=k))
prior=pd.read_csv(reg('earlier',pre/'results/search_cohorts.csv'),usecols=['tic','batch','n'])
for r in prior[prior.tic.isin(ids)].itertuples():
    x.loc[x.tid==r.tic,'old_batch']=str(r.batch)
    x.loc[x.tid==r.tic,'old_n']=r.n
    f=pd.read_csv(D/'guarded.csv')
    for sec in str(f[f.tid==r.tic].iloc[0].short).split():
        if sec=='nan':continue
        history.append(dict(tid=r.tic,sector=int(sec),product='spoc',role='prior cohort, possible exposure',receipt_count=0,source='prior'))
q=pd.DataFrame(history);print(q.groupby(['source','role']).size())
assert q.groupby(['tid','sector','product']).role.nunique().max()==1
x['prior_ffi']=x.tid.isin(set(entries.loc[entries['product']=='ffi','tid']))
x['prior_spoc']=x.tid.isin(set(entries.loc[entries['product']=='spoc','tid']))
x['forbidden']='ALL TESS'
print('other close',x.loc[x[['survey_other_arcsec','hybrid_other_arcsec']].min(axis=1)<315.,['epic','tid','survey_other_arcsec','hybrid_other_arcsec']].to_dict('records'))
q.to_csv(D/'prior_tess_roles.csv',index=False)
x.to_csv(D/'prior_tess.csv',index=False,float_format='%.14g')
(D/'prior_tess_sources.json').write_text(json.dumps(catalog,indent=2)+'\n')
