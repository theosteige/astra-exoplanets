"""Metadata-only audit for a new epoch of an already processed star.
All previously processed data and 2-minute exposures through S109 are discovery
only. A star that was used in a full-frame test is ineligible. Guard by position
against all other allocations, regardless of their use of discovery or test data.
"""
from pathlib import Path
import hashlib, sys, os, json, gzip, time
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
import select_stars as ss
from footprint import project

HERE=Path(__file__).resolve().parents[1]/'revisit'
AUDIT=Path('revisit_work')
OLD=ss.BASE
IDX=ss.IDX
def dig(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def xyz(t):
    a,b=np.radians(t.ra.to_numpy()),np.radians(t.dec.to_numpy())
    return np.array([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]).T
def minsep(s,g):
    i=g[['ra','dec']].dropna().drop_duplicates()
    return np.rad2deg(2*np.arcsin(np.minimum(1,cKDTree(xyz(i)).query(xyz(s))[0]/2)))*3600
def mdirs(base):
    rows=[]
    for u in ['data/sparse','data/tpf','data/focused','data/extra_sectors']:
        rows+= [(int(p.name),u)for p in (base/u).glob('*') if p.name.isdigit()]
    for p in sorted((base/'results/extra_sectors').glob('*_lock.csv')):
        rows+=[(int(k),str(p.relative_to(base)))for k in set(pd.read_csv(p).tic)]
    return pd.DataFrame(rows,columns=['tic','name']).sort_values(['tic','name']).drop_duplicates()
def sources():
    r=Path('k2/design')
    return [*sorted(r.glob('**/sample.csv')),r/'superstamp/clusters.csv',r/'optics/analog.csv',
        Path('k2/findings/isolated/212621588/test_design/analog.csv'),
        Path('survey/stars.csv'),Path('survey/hybrid/stars.csv.gz'),Path('outer/target_list.csv'),Path('outer/mearth/stars.csv.gz'),Path('outer/mearth/qualified.csv.gz'),
        Path('ttv/sample.csv'),Path('ttv/portable/sample.csv'),Path('ttv/ngts/mirror/all_guard.csv'),
        *sorted(Path('ttv').glob('*/roster.csv')),Path('ffi/cohort.csv'),Path('ffi/field_supplement.csv'),Path('ffi2/roster.csv')]
def guard(x):
    checks=[]
    z=x[['tic','source_id','ra16','dec16']].rename(columns={'ra16':'ra','dec16':'dec'}).copy()
    gnames=sources()
    for p in gnames:
        b=pd.read_csv(p,low_memory=False,dtype={j:'str'for j in ('source_id','TIC','tic','tid','tic2','Gaia','GaiaDR3')})
        matches=np.zeros(len(x),bool)
        for j in ('tic','TIC','tid','tic2','Gaia','GaiaDR3','source_id'):
            if j in b:
                key='source_id' if j in ('Gaia','GaiaDR3','source_id')else 'tic'
                matches|=x[key].astype(str).isin(set(b[j].astype(str).str.replace(r'\.0$','',regex=True))).to_numpy()
        sep=np.full(len(x),1e6)
        if {'ra16','dec16'}<=set(b):
            sep=minsep(z,b[['ra16','dec16']].rename(columns={'ra16':'ra','dec16':'dec'}))
        if {'ra','dec'}<=set(b):
            sep=np.minimum(sep,minsep(z,b))
        sep[matches]=0
        z[str(p)]=sep
        checks.append(dict(path=str(p),sha256=dig(p),rows=len(b),matched=int(matches.sum()),excluded=int((sep<300).sum())))
    x['guard']=z[[str(p)for p in gnames]].min(axis=1).to_numpy()
    old=mdirs(OLD)
    old.to_csv(AUDIT/'prior_fullframe.csv',index=False)
    x['prior_ffi']=x.tic.isin(old.tic)
    o=pd.read_parquet(IDX/'coordinates.parquet')
    print('prior FFI by TIC',len(old.tic.unique()),'coords',list(o.columns)[:18],flush=True)
    pd.DataFrame(checks).to_csv(AUDIT/'guards.csv',index=False)
    z.to_csv(AUDIT/'guard_dist.csv.gz',index=False,float_format='%.7f')
    sky=o[o.tic.isin(old.tic)]
    assert len(sky)>0
    print('earlier full frame coordinates',len(sky),sky.tic.nunique(),flush=True)
    x['oldsep']=minsep(z,sky)
    x['guard']=np.minimum(x.guard,x.oldsep)
    return x
def prev():
    old=pd.read_csv(OLD/'results/search_cohorts.csv')
    df=pd.read_parquet(IDX/'local.parquet')
    d=df.merge(old[['tic','batch']],on='tic',validate='one_to_one')
    d=ss.calc(d)
    x=d.loc[d.rad.between(.078,.58)&(d.ts<=4100)&d.color.between(1.58,5.1)&d.mass.between(.065,.68)&(d.parallax>0)&(d.tmag<16.7)&(d.gcns_prob>.45)&(d.wd_prob<.15)&(d.sep<2)].copy()
    return x
def inventory():
    AUDIT.mkdir(exist_ok=True)
    x=prev()
    x=guard(x)
    print('targets',len(x),'pass',sum((x.guard>300)&~x.prior_ffi),flush=True)
    x=x.sort_values('sep').drop_duplicates('source_id').copy()
    v=pd.concat([pd.read_parquet(p,columns=['tic','sector','file']) for p in sorted(IDX.glob('s[0-9][0-9][0-9][0-9].parquet'))],ignore_index=True)
    v=v[v.tic.isin(x.tic)]
    assert v.sector.max()==109 and len(v.drop_duplicates(['tic','sector']))==len(v)
    u=v.groupby('tic').sector.agg(lambda a:' '.join(map(str,sorted(a))))
    x['used']=x.tic.map(u)
    assert (x.used.str.split().map(len)==x.n).all()
    v.to_csv(AUDIT/'older.csv.gz',index=False)
    geo=project(x)
    geo['overlap']=geo.duplicated(['tic','sector'],keep=False)
    geo=geo.sort_values('edge',ascending=False).drop_duplicates(['tic','sector'])
    geo=geo.merge(v[['tic','sector','file']],on=['tic','sector'],how='outer')
    geo['unseen']=geo.file.isna()&~geo.overlap.fillna(True).astype(bool)&(geo.edge>=8.)
    new=geo[geo.unseen].groupby('tic').sector.agg(lambda a:' '.join(map(str,sorted(a))))
    x['available']=x.tic.map(new).fillna('')
    x['navail']=x.available.str.split().map(len)
    x['fscore']=x.zs*np.sqrt(x.navail/x.n)
    geo.to_csv(AUDIT/'geometry.csv.gz',index=False)
    x.to_csv(AUDIT/'assessment.csv.gz',index=False)
    keep=x[(x.navail>0)&(x.guard>=300)&~x.prior_ffi]
    print(keep.groupby('batch').agg(stars=('tic','size'),nobs=('navail','sum'),medZ=('zs','median'),above3=('zs',lambda t:(t>3).sum()),clean=('ruwe',lambda t:(t<1.4).sum())).round(2))
    print('potential',len(keep[(keep.zs>=2.5)&(keep.fscore>=1.2)]))
    print('110/111',geo[geo.unseen&(geo.sector>=110)].groupby('sector').size())
if __name__=='__main__':inventory()
