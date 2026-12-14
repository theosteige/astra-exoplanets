"""Static guard audit. No new flux products and no release of any TESS data."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from nearby_catalog import guard
from block19_catalog import D,DEST,emit,read,pin,sha,preselect
from block19_guard import extended
from extended19_guard import proposed,add,NEW,summary
from reseed_catalog import AGES

from unused19_guard import OUT as UNUSED,FOOTPRINT
from faint19_catalog import DEST as OUT,forecast


def potential():
    x=forecast()
    assert len(x)==562 and x.epic.is_unique
    for base in (DEST,NEW,UNUSED):assert not set(x.epic)&set(read(base/'sample.csv').epic)
    return x


def static(pre,root):
    x,z,meta=extended(potential(),pre,root)
    parent=root/'astra-exoplanets/habitable-zone'
    add(x,z,meta,'revisit',parent/'revisit/allocation.csv.gz',True,315.)
    add(x,z,meta,'temper',parent/'temper/roster.csv.gz',False,315.)
    add(x,z,meta,'UVES',root/'outer/uves/identities.csv',True,400.)
    def check(label,file,columns,moving=False):
        cat=pd.read_csv(file,dtype=str)
        original=len(cat)
        if moving:
            assert sha(file.read_bytes())==FOOTPRINT and len(cat)==3704 and cat.source_id.is_unique
            assert (cat.origin=='neighbor').sum()==24
            cat=cat.assign(tic=cat.tic.fillna('').str.split()).explode('tic').reset_index(drop=True)
            for col in ('ra','dec','pmra','pmdec'):cat[col]=pd.to_numeric(cat[col],errors='coerce')
            assert cat.ra.notna().all()and cat.dec.notna().all()
            steps=[]
            for year in (2000.,2016.,2017.5,2022.,2027.,2029.):
                a=cat.copy()
                a.ra+=(year-2016.)*cat.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(cat.dec)))
                a.dec+=(year-2016.)*cat.pmdec.fillna(0.)/3.6e6
                steps.append(a)
            cat=pd.concat(steps,ignore_index=True)
        sep,dup,bad=guard(x,cat,columns,315.,AGES)
        z[label]=bad;z[label+'_arcsec']=sep;z[label+'_duplicate']=dup
        meta['guards'][label]=dict(n=original,limit=315.,sha256=sha(file.read_bytes()),blocked=int(bad.sum()))
    check('resolved',root/'ttv/resolved/metadata.csv',(None,'TIC','GaiaDR3','ra','dec'))
    check('FFIused',root/'ttv/ffi_footprint.csv',(None,'tic','source_id','ra','dec'),True)
    check('block',DEST/'sample.csv',('epic','tid','Gaia','ra','dec'))
    check('extended',NEW/'sample.csv',('epic','tid','Gaia','ra','dec'))
    check('unused',UNUSED/'sample.csv',('epic','tid','Gaia','ra','dec'))
    hires=root/'outer/hires25/priority.csv'
    assert sha(hires.read_bytes())=='536c516770606a5af46947505a4d85792982906a52ced3236200bcb4e1e95488'
    add(x,z,meta,'HIRES',hires,True,400.)
    x['original_ffi_geometry']=z.FFIinitial

    x['first_exclusion']=x.pass_guard
    x=x.drop(columns='pass_guard')
    names=[k for k in meta['guards']if k!='FFIinitial']
    x['nearest']=z[[k+'_arcsec'for k in names]].min(axis=1)
    x['duplicate']=z[[k+'_duplicate'for k in names]].any(axis=1)
    x['outside']=z[names].any(axis=1)
    x['reserved_ok']=~x.duplicate&~x.outside&(x.nearest>=315.+x['pad'])
    x['reserved_ok']&=x.prior.eq('')&x.alternate_product.eq('')&(x.two_min==0)
    x=x.rename(columns={'first_exclusion':'full_geometry_pass'})
    meta.update(label='Additional faint or internally detectable hosts. No new K2 or TESS flux authorization.',
        policy='Only previously unallocated K2 blocked stars fainter than T=15.5 with joint sensitivity or with strong internal sensitivity. Require active 3704 direction FFI union and other guards clear. No TESS access. Distances at least 315 arcsec plus motion. 400 for selected RV programs.',
        inactive_veto='FFIinitial',accepted=int(x.reserved_ok.sum()))
    emit(OUT/'candidates.csv.gz',x);emit(OUT/'overlaps.csv.gz',z)
    pin(OUT/'provenance.json',(json.dumps(meta,indent=2)+'\n').encode())


def select():
    x=read(OUT/'candidates.csv.gz');z=read(OUT/'overlaps.csv.gz')
    meta=json.loads((OUT/'provenance.json').read_bytes())
    orig=potential()
    assert list(x.epic)==list(z.epic)==list(orig.epic)
    assert meta['guards']['FFIused']['sha256']==FOOTPRINT
    names=[k for k in meta['guards']if k!='FFIinitial']
    sep=z[[k+'_arcsec'for k in names]].min(axis=1)
    dup=z[[k+'_duplicate'for k in names]].any(axis=1)
    accepted=(~dup)&(~z[names].any(axis=1))&(sep>=315.+x['pad'])
    accepted&=x.prior.isna()&x.alternate_product.isna()&(x.two_min==0)
    assert (accepted==x.reserved_ok).all()
    summary(x)
    print('Actual FFI vetoes',z.FFIused.sum(),'original geometry-only sample',x.loc[accepted,'original_ffi_geometry'].sum())
    y=x[accepted];print('Admitted',y.groupby(['faint','joint','K2_only']).size(),'min FFI',z[accepted].FFIused_arcsec.min())
    print('K2 reach <=1.25',sum(y.internal_r<=1.25),'<=1.6',sum(y.internal_r<=1.6),'multi',sum(y.n>=2),'none',sum(y.n==0))
    print('Recent Venus <10',sum(y.prv<10.),' <13',sum(y.prv<13.),'runaway <13',sum(y.prg<13.))
    print('HIRES',z[accepted].HIRES_arcsec.min())
    return x[accepted].copy()


if __name__=='__main__':
    if len(sys.argv)>1:static(Path(sys.argv[1]),Path(sys.argv[2]))
    select()
