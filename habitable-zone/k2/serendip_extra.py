"""Resolve guard overlaps not represented by the main K2 static inventory."""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from acquire import sha
from latek_candidates import sph
from serendip_guard import RUN
from block19_catalog import read
from nearby_catalog import guard
from reseed_catalog import AGES

def build(pre,root):
    x=read(RUN/'power3.csv')
    g=x[['epic','tid','source_id','ra16','dec16','pmra','pmdec','pad']].copy()
    g['Gaia']=g.source_id;g['ra']=g.ra16;g['dec']=g.dec16
    z=g[['epic','tid']].copy();meta={}
    for label,path,ids in [
        ('companion',root/'ttv/companion/potential.csv',(None,None,None,'ra','dec')),
        ('ps',pre/'results/ps_compact.csv',(None,'tic','gaia_dr3_id','ra','dec')),
        ('toi',pre/'ref/nasa_toi.dat',(None,'tid',None,'ra','dec')),
        ('ctoi',pre/'ref/exo_ctoi.dat',(None,'TIC ID',None,'RA','Dec')),
        ('ngts',root/'ttv/ngts/roster.csv',(None,None,'source_id','ra','dec')),
        ('opened',root/'ttv/ffi_footprint.csv',(None,'tic','source_id','ra','dec')),
        ('outerK2',root/'outer/kbridge/stars.csv',('epic','tic','gaia','ra','dec')),
        ('outerRV',root/'outer/xm/priority.csv',(None,'tic','source_id','ra16','dec16'))]:
        r=pd.read_csv(path,dtype=str)
        if label=='ps':r['gaia_dr3_id']=r.gaia_dr3_id.str.split().str[-1]
        d,dup,bad=guard(g,r,ids,400.,AGES)
        z[label+'_arcsec']=d;z[label+'_id']=dup
        meta[label]=dict(rows=len(r),sha256=sha(path.read_bytes()),nearest=float(np.min(d)),duplicates=int(dup.sum()))
    u=pre/'data/index/coordinates.parquet'
    d=pd.read_parquet(u,columns=['tic','ra','dec'],use_threads=False).dropna().drop_duplicates('tic')
    tree=cKDTree(sph(d,'ra','dec'))
    dist,ix=tree.query(sph(x,'ra16','dec16'),workers=1)
    z['all_short_geometry_arcsec']=np.rad2deg(2.*np.arcsin(dist/2.))*3600.
    z['all_short_geometry_tid']=d.tic.to_numpy()[ix]
    meta['all_short_geometry']=dict(rows=len(d),sha256=sha(u.read_bytes()),
               scope='Geometric metadata only. The prior exposure masks are applied separately.')
    base=root/'outer/kbridge'
    for role in ('tess','k2','cheops'):
        path=base/(role+'.csv');r=pd.read_csv(path,dtype=str)
        assert not set(x.tid)&set(r.tic) and ('epic'not in r or not set(r.epic)&set(x.epic))
        meta['outer_'+role]=dict(rows=len(r),sha256=sha(path.read_bytes()),conflicts=0)
    print(z[x.high|x.secondary].filter(like='arcsec').min(),flush=True)
    print(z[x.high|x.secondary].filter(like='_id').sum(),flush=True)
    z.to_csv(RUN/'extra.csv',index=False,float_format='%.14g')
    (RUN/'extra.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__':build(Path(sys.argv[1]),Path(sys.argv[2]))
