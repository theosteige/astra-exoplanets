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

OUT=D/'unused19'
FOOTPRINT='4958a039d6d58adc156fda71d7fb09f5e648d9881cfa18b68ec7e3c4b0304252'


def potential():
    candidates=[]
    for label,base,s in [('primary',DEST,preselect()),('additional',NEW,proposed())]:
        earlier=read(base/'candidates.csv.gz')
        y=read(base/'overlaps.csv.gz')
        assert list(s.epic)==list(y.epic)==list(earlier.epic)
        guards=json.loads((base/'provenance.json').read_bytes())['guards']
        names=[v for v in guards if v!='FFIinitial']
        distance=y[[v+'_arcsec'for v in names]].min(axis=1)
        s['screen']=label
        s['initial_arcsec']=y.FFIinitial_arcsec
        s['initial_duplicate']=y.FFIinitial_duplicate
        s['original_non_geometry']=y[names].any(axis=1)|y[[v+'_duplicate' for v in names]].any(axis=1)
        s['original_non_geometry']|=(distance<315.+earlier['pad'])|earlier.prior.notna()|earlier.alternate_product.notna()|(earlier.two_min!=0)
        s['original_minimum']=distance
        candidates.append(s.loc[y.FFIinitial].copy())
    x=pd.concat(candidates,ignore_index=True)
    assert x.epic.is_unique and len(x)==732
    x=x.sort_values(['limiting_r','epic']).reset_index(drop=True)
    for base in (DEST,NEW):assert not set(x.epic)&set(read(base/'sample.csv').epic)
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
    assert z.FFIinitial.all()
    x['first_exclusion']=x.pass_guard
    x=x.drop(columns='pass_guard')
    names=[k for k in meta['guards']if k!='FFIinitial']
    x['nearest']=z[[k+'_arcsec'for k in names]].min(axis=1)
    x['duplicate']=z[[k+'_duplicate'for k in names]].any(axis=1)
    x['outside']=z[names].any(axis=1)
    x['reserved_ok']=~x.original_non_geometry&~x.duplicate&~x.outside&(x.nearest>=315.+x['pad'])
    x['reserved_ok']&=x.prior.eq('')&x.alternate_product.eq('')&(x.two_min==0)
    assert not x.first_exclusion.any()
    x=x.rename(columns={'first_exclusion':'full_geometry_pass'})
    meta.update(label='Geometry-only FFI exclusions. No new K2 or TESS flux authorization.',
        policy='Only rows rejected by the entire original FFI geometry set considered. Preserve every original veto other than FFIinitial, recompute all guards, require active 3704 direction FFI union and other guards clear. No TESS access. Distances at least 315 arcsec plus motion. 400 for selected RV programs.',
        inactive_veto='FFIinitial',original_off_geometry=int((~x.original_non_geometry).sum()),accepted=int(x.reserved_ok.sum()))
    emit(OUT/'candidates.csv.gz',x);emit(OUT/'overlaps.csv.gz',z)
    pin(OUT/'provenance.json',(json.dumps(meta,indent=2)+'\n').encode())


def select():
    x=read(OUT/'candidates.csv.gz');z=read(OUT/'overlaps.csv.gz')
    meta=json.loads((OUT/'provenance.json').read_bytes())
    orig=potential()
    assert list(x.epic)==list(z.epic)==list(orig.epic) and (x.original_non_geometry==orig.original_non_geometry).all()
    assert meta['guards']['FFIused']['sha256']==FOOTPRINT
    names=[k for k in meta['guards']if k!='FFIinitial']
    sep=z[[k+'_arcsec'for k in names]].min(axis=1)
    dup=z[[k+'_duplicate'for k in names]].any(axis=1)
    accepted=~orig.original_non_geometry&(~dup)&(~z[names].any(axis=1))&(sep>=315.+x['pad'])
    accepted&=x.prior.isna()&x.alternate_product.isna()&(x.two_min==0)
    assert (accepted==x.reserved_ok).all()
    summary(x)
    print('Original otherwise eligible',(~orig.original_non_geometry).sum(),'FFI blocks',z.FFIused.sum())
    print('Admitted by group',x[accepted].screen.value_counts().to_dict(),'min FFI',z[accepted].FFIused_arcsec.min())
    return x[accepted].copy()


if __name__=='__main__':
    if len(sys.argv)>1:static(Path(sys.argv[1]),Path(sys.argv[2]))
    select()
