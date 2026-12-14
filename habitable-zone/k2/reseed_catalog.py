"""Metadata-only C16 and external access audit. These tables contain no exposures."""
import json,sys,gzip
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from acquire import D,A,sha
from nearby_catalog import pin,prior_hits,guard,sph
from host_inventory import apply_masks,KEYS
from return19_catalog import NAMES
from singlefold_catalog import table
from tail19_plan import geometry
from coherent_catalog import coordinates,inventory

DEST=D/'reseed'
DT={'epic':str,'tid':str,'Gaia':str,'tic_gaia':str,'GAIA':str,'train':str,'test':str}
AGES=(-16.,0.,1.5,13.,16.,17.5,22.,27.,29.)


def save(name,x):
    b=x.to_csv(index=False,lineterminator='\n',float_format='%.14g').encode()
    if name.endswith('.gz'):b=gzip.compress(b,compresslevel=6,mtime=0)
    pin(DEST/name,b)


def read(p):
    return pd.read_csv(p,dtype=DT)


def candidates():
    x=read(D/'coherent/potential.csv')
    audit=read(D/'coherent/audit.csv')
    x=x.merge(audit[['epic','reason']],on='epic',validate='one_to_one')
    x['route']=np.where(x.reason.isna(),'revisit','gap')
    y=read(D/'latek/sample.csv').query("train=='5 18'").copy()
    y['route']='late'
    tic=pd.concat([read(D/'stellar.csv'),read(D/'latek/tic.csv')])
    tic=tic[['epic','ID','GAIA','Jmag','Kmag','GAIAmag','pmRA','pmDEC','disposition','duplicate_id']]
    tic=tic.rename(columns={'GAIA':'TIC_id','pmRA':'upa','pmDEC':'upd'})
    m=pd.concat([x,y],ignore_index=True)
    m=m[[k for k in x.columns if k not in ('control','tic_gaia')]]
    assert len(m)==806 and m.epic.is_unique
    tic=tic[tic.epic.isin(m.epic)]
    m=m.merge(tic,on='epic',how='left',validate='one_to_one')
    assert (m.ID.astype(str)==m.tid).all()
    m=m[m['train'].eq('5 18')&m.test.eq('16')].copy()
    assert len(m)==806
    m['pmra']=m['upa'];m['pmdec']=m['upd']
    m['Gaia']=m.Gaia.fillna(m.TIC_id).fillna('')
    m['alias_risk']=m.Gaia.eq('')|(m.Gaia!=m.TIC_id)|m.disposition.notna()|m.duplicate_id.notna()
    m=geometry(m).sort_values('epic').reset_index(drop=True)
    return m


def checks(pre,root):
    x=candidates()
    x,z,prior,info=apply_masks(pre,root,x)
    # Mandatory disjoint release relative to all other stars. Discard only
    # the exact same object's own training assignment from the overlap check.
    def use(label,cat,keys,p=None,radius=315.):
        sep,dup,bad=guard(x,cat.copy(),keys,radius,AGES)
        z[label]=bad;z[label+'_arcsec']=sep;z[label+'_duplicate']=dup
        info[label]=dict(limit=radius,n=len(cat),blocked=int(bad.sum()),sha256=sha(p.read_bytes())if p else None)
    for label,p in [('K2primary',D/'sample.csv'),('K2late',D/'latek/sample.csv'),('K2coherent',D/'coherent/sample.csv')]:
        y=table(p,KEYS);use(label,y[~y.epic.isin(x.epic)],KEYS,p)
    use('prior',prior[~prior.epic.isin(x.epic)],KEYS)
    # Visits with an open C16 record are excluded even if the source is in the discovery pool.
    c16=coordinates(inventory(root),root)
    use('C16',c16,KEYS)
    v=sph(x,'ra','dec')
    sep=np.rad2deg(2.*np.arcsin(np.clip(cKDTree(v).query(v,k=2,workers=1)[0][:,1]/2.,0,1)))*3600.
    dup=np.logical_or.reduce([x[k].duplicated(keep=False)&x[k].notna()&x[k].ne('')for k in ('tid','Gaia','tm_name')])
    z['peers_arcsec']=np.round(sep,3);z['peers_duplicate']=dup
    z['peers']=(sep<315.)|dup
    info['peers']=dict(limit=315.,n=len(x),blocked=int(z.peers.sum()))
    for label,filename,keys,radius in [
            ('tail19','design/tail19/sample.csv',KEYS,315.),
            ('return19','design/return19/sample.csv',KEYS,315.),
            ('NGTS_physical',root/'ttv/ngts/mirror/all_guard.csv',(None,None,None,'ra','dec'),315.),
            ('NGTS_alternate',root/'ttv/ngts/mirror/verified.json',(None,None,None,'ra','dec'),315.),
            ('ridge',root/'ttv/ridge/roster.csv',(None,'tic','source_id','ra','dec'),315.),
            ('CORALIE',root/'outer/coralie/grouped.csv',(None,None,None,'ra','dec'),400.),
            ('SPIRou',root/'outer/spirou/guard.csv',(None,'tic','source_id','ra16','dec16'),400.)]:
        p=Path(filename)
        cat=pd.read_json(p)if p.suffix=='.json'else table(p)
        if label=='SPIRou':
            cat=cat[cat.target_name.isin(NAMES)]
            assert set(cat.target_name)==NAMES
        use(label,cat,keys,p,radius)
    x=x.drop(columns=['exclusions','overlap'])
    x['minimum_arcsec']=z[[k for k in z if k.endswith('_arcsec')]].min(axis=1)
    x['paired_id']=z[[k for k in z if k.endswith('_duplicate')]].any(axis=1)
    x['first_reject']=z[list(info)].any(axis=1)
    x['static_pass']=~(x.first_reject|x.paired_id|x.alias_risk|x.known.fillna(False))&(x.minimum_arcsec>=315.+x['pad'])
    x['prior'],ref=prior_hits(x,pre/'ref',root/'refs')
    x['static_pass']&=x.prior.eq('')
    details=dict(guards=info,references=ref,rows=len(x),instrument='Catalog metadata and local filenames only.')
    return x,z,c16,details


def main(pre,root,commit=False):
    x,z,c16,meta=checks(pre,root)
    print(x.groupby('route').agg(total=('epic','size'),identity=('alias_risk','sum'),same_id=('paired_id','sum'),
                                   old_overlaps=('first_reject','sum'),usable=('static_pass','sum')))
    print(x[x.static_pass].groupby(['route','reason'],dropna=False).size())
    print(x[x.static_pass].groupby('route')[['mag','t','prv','Kmag','parallax','r']].median().round(2))
    print(x[x.static_pass].groupby('route').parallax.count())
    if commit:
        DEST.mkdir(parents=True,exist_ok=True)
        save('candidates.csv.gz',x);save('checks.csv.gz',z);save('c16.csv',c16)
        pin(DEST/'provenance.json',(json.dumps(meta,indent=2)+'\n').encode())


if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),'--save'in sys.argv)
