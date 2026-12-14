"""Static census of prior K2 allocations with a planet listing or imaging metadata."""
import sys,re,json
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from acquire import A,D,sha
from block19_catalog import read,emit,pin
from block19_geometry import projected
from rank_k2 import stellar
from reseed_catalog import AGES
from precision_catalog import tic_catalog
from block19_guard import extended
from nearby_catalog import guard
from unused19_guard import FOOTPRINT

DEST=D/'imaged'
LEDGERS={'primary':D,'external':D/'external','blocked':D/'blocked'}


def parent():
    x=read(D/'host_inventory/census.csv.gz')
    k=x[['epic','tid','hostname','camps','periods','clocks','confirmed','identity_risk','imaged','sy_tmag','Gaia']].copy()
    k=k.rename(columns={'Gaia':'catalog_gaia'})
    k['imaged']=k.imaged.fillna('')
    p=pd.read_csv(A/'k2pandc.csv',usecols=['epic_hostname','pl_name','disposition','default_flag','pl_orbper',
        'pl_tranmid','pl_trandur','pl_rade','pl_trandep'])
    p=p[(p.default_flag==1)&p.disposition.isin(('CONFIRMED','CANDIDATE'))].copy()
    p['epic']=p.epic_hostname.str.extract(r'(\d{9})')
    g=p[(p.pl_orbper>.35)&(p.pl_tranmid>0)].groupby('epic')
    k['smallest']=k.epic.map(g.pl_rade.min())
    k['inner']=k.epic.map(g.pl_orbper.min())
    rosters=[]
    for tag,path in LEDGERS.items():
        a=read(path/'sample.csv')
        for key in ['train','test']:
            a[key]=a[key].fillna('').astype(str).str.replace(r'\.0$','',regex=True)
        a['roster']=tag
        rosters.append(a)
    v=pd.concat(rosters,ignore_index=True)
    names='epic tid roster ra dec Gaia tm_name mag r mass t lum prv prg pem Tmag TESS snr1 blend train test kind control flags'.split()
    q=k.merge(v[names],how='inner',on=['epic','tid'],validate='one_to_one')
    assert len(q)==165 and q.epic.is_unique
    q['ao']=q.imaged!=''
    a=tic_catalog()
    g=pd.read_csv(D/'stellar.csv',dtype={'ID':str,'GAIA':str,'TWOMASS':str})
    g['tid']=g.ID.astype(str)
    a=pd.concat([a,g],ignore_index=True).drop_duplicates('tid').set_index('tid')
    for col,key in (('pmra','pmRA'),('pmdec','pmDEC'),('plx','plx'),('e_plx','e_plx'),('tra','ra'),('tdec','dec'),
                    ('Kmag','Kmag'),('Jmag','Jmag'),('tic_radius','rad'),('tic_mass','mass'),('tic_blend','contratio'),
                    ('tic_teff','Teff'),('tic_mag','Tmag'),('tic_lum','lum')):
        q[col]=pd.to_numeric(q.tid.map(a[key]),errors='coerce')
    q['tic_gaia']=q.tid.map(a['GAIA']).astype('string').str.replace(r'\.0$','',regex=True)
    q['tic_2mass']=q.tid.map(a['TWOMASS'])
    q['epic_gaia']=q.Gaia
    q['Gaia']=q.Gaia.fillna(q.tic_gaia).fillna(q.catalog_gaia)
    q['tic_issue']=q.tid.map(a.duplicate_id).notna()|q.tid.map(a.disposition).notna()
    q['dgaia']=(q.tic_gaia.notna()&q.Gaia.ne(q.tic_gaia)).fillna(False)
    q['d2mass']=(q.tic_2mass.notna()&q.tm_name.str.split('J').str[-1].ne(q.tic_2mass)).fillna(False)
    q['pm_sep']=np.minimum.reduce([np.hypot((q.ra-q.tra)*3600*np.cos(np.deg2rad(q.dec))-k*q.pmra.fillna(0)/1000.,
                                            (q.dec-q.tdec)*3600-k*q.pmdec.fillna(0)/1000.)for k in (-16.,-.5,0.,4.,10.,16.)])
    q['tm']=q.Tmag.fillna(q.sy_tmag).fillna(q.tic_mag)
    q['blend']=q.blend.fillna(q.tic_blend)
    q['mk']=q.Kmag+5*np.log10(q.plx.where(q.plx>0.)/100.)
    q['mkr']=1.9515-.352*q.mk+.0168*q.mk*q.mk
    q['mkm']=10**np.polynomial.polynomial.polyval(q.mk-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
    q['dsize']=abs(q.mkr/q.r-1.)
    q['inner_small']=(q.inner<q.prv)&(q.smallest<=6.)
    q['tm_name']=q.tm_name.replace('',np.nan)
    q['imaging']=q.imaged.replace('',np.nan)
    return q,p[p.epic.isin(q.epic)].copy()


def tess(root,pre,x):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    # TIC coordinates in this crossmatch are at the J2000 reference epoch.
    aligned=x.copy()
    aligned.ra=x.tra.fillna(x.ra);aligned.dec=x.tdec.fillna(x.dec)
    positions=projected(aligned,22.5)
    ids=set(x.tid);index=pre/'data/index'
    cat=pd.read_parquet(index/'coordinates.parquet',columns=['tic','ra','dec','sector','camera','ccd'],use_threads=False)
    cat['tic']=cat.tic.astype(str)
    full=[]
    for p in sorted(index.glob('s[0-9][0-9][0-9][0-9].parquet')):
        a=pd.read_parquet(p,columns=['sector','tic','file','release'],use_threads=False)
        a=a[a.tic.isin(x.tid.astype(int))].copy()
        a.tic=a.tic.astype(str)
        a=a.merge(x[["tid","epic"]],left_on="tic",right_on="tid")
        full.append(a)
    all_files=pd.concat(full,ignore_index=True)
    assert not all_files.duplicated(['epic','sector']).any()
    old=set(pd.read_csv(pre/'results/search_cohorts.csv',usecols=['tic'],dtype=str).tic)
    for group in ('prep','lc','dv','tpf','focused','sparse','extra_sectors'):
        old|={p.stem for p in (pre/'data'/group).glob('*')if p.stem.isdigit()}
    for p in (pre/'results/extra_sectors').glob('*_lock.csv'):
        old|=set(pd.read_csv(p,dtype=str,usecols=['tic']).tic)
    for data,prefix in ((positions,'geom'),(all_files,'short')):
        x[prefix]=x.epic.map(data.groupby('epic').sector.apply(lambda s:' '.join(map(str,sorted(set(s)))))).fillna('')
        x['n_'+prefix]=x.epic.map(data.groupby('epic').sector.nunique()).fillna(0).astype(int)
    x['prior_tic']=x.tid.isin(old)
    return x,positions,all_files,cat[cat.tic.isin(old)].drop_duplicates('tic').copy()


if __name__=='__main__':
    q,p=parent()
    v,g,f,b=tess(Path(sys.argv[2]),Path(sys.argv[1]),q)
    for tag,df in [('pre',v),('positions',g),('files',f),('planets',p)]:
        df.to_csv('tmp/fresh/'+tag+'.csv',index=False)
    print('Sizes',len(v),len(g),len(f),len(b))
    display=['epic','tid','roster','prv','tm','short','test','dsize','dgaia','d2mass','prior_tic']
    print(v[v.inner_small&v.ao].sort_values('prv')[display].round(2).to_string(index=False))
