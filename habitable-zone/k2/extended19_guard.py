"""Static enlargement of the censored candidate list, without new measurements."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from nearby_catalog import guard
from block19_catalog import D,DEST,emit,read,pin,sha
from block19_guard import extended
from reseed_catalog import AGES

NEW=D/'extended19'


def proposed():
    x=read(DEST/'potential.csv.gz')
    f=read(DEST/'corrected.csv.gz')
    x['n']=x.epic.map(f.groupby('epic').size()).fillna(0).astype(int)
    x['sectors']=x.epic.map(f.groupby('epic').sector.apply(lambda s:' '.join(map(str,sorted(s)))))
    x['k2_earth']=x.snr1*np.sqrt(48./68.)
    x['tess_earth']=x.depth1*np.sqrt(x.dur_h*20.*x.n/x.prg)/np.hypot(60.,220.*10**(.255*(x.Tmag-10.)))/np.sqrt(1.+x.blend)
    x['limiting_r']=np.minimum(x.k2_earth/8.,x.tess_earth/3.5).replace(0.,np.nan)**-.5
    z=x[x.stellar_ok&(x.n>=1)&(x.limiting_r<=2.5)&((x.n==1)|(x.limiting_r>2.0))]
    assert len(z)==1232
    assert not set(z.epic).intersection(read(DEST/'candidates.csv.gz').epic)
    return z.sort_values(['limiting_r','epic']).reset_index(drop=True)


def add(x,z,meta,label,path,moving,limit):
    cat=pd.read_csv(path,dtype=str)
    original=len(cat);keys=(None,'tic','source_id','ra16','dec16')if moving else(None,None,None,'ra','dec')
    if moving:
        cat=cat[['tic','source_id','ra16','dec16','pmra','pmdec']].copy()
        for col in keys[-2:]+('pmra','pmdec'):cat[col]=pd.to_numeric(cat[col],errors='coerce')
        assert cat.ra16.notna().all()and cat.dec16.notna().all()
        cases=[]
        for offset in (-16.,0.,1.5,6.5,11.,13.):
            a=cat.copy()
            a.ra16+=offset*cat.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(cat.dec16)))
            a.dec16+=offset*cat.pmdec.fillna(0.)/3.6e6
            cases.append(a)
        cat=pd.concat(cases,ignore_index=True)
    sep,dup,bad=guard(x,cat,keys,limit,AGES)
    z[label]=bad;z[label+'_arcsec']=sep;z[label+'_duplicate']=dup
    meta['guards'][label]=dict(n=original,limit=limit,sha256=sha(path.read_bytes()),blocked=int(bad.sum()))


def summary(x):
    print('Eligibility',len(x),'aggregate pass',int(x.reserved_ok.sum()))
    ok=x[x.reserved_ok]
    print('Single',int((ok.n==1).sum()),'3+',int((ok.n>=3).sum()),'4+',int((ok.n>=4).sum()),'two-minute',int(ok.two_min.sum()))
    print('Recent Venus <= 18',int((ok.prv<=18.).sum()),'<=15',int((ok.prv<=15.).sum()),'short HZ',int((ok.prg<18.).sum()))
    print('Sensitivity <=1.6',int((ok.limiting_r<=1.6).sum()),'<=2.2',int((ok.limiting_r<=2.2).sum()))
    print('Closest',ok.nearest.min(),'campaigns',ok.train.value_counts().to_dict())
    print('AO',x[x.imaging.notna()][['epic','tid','imaging','reserved_ok','nearest','prv','r','two_min','prior']].to_string(index=False))


def select():
    x=read(NEW/'candidates.csv.gz');z=read(NEW/'overlaps.csv.gz')
    meta=json.loads((NEW/'provenance.json').read_bytes())
    original=proposed()
    assert list(x.epic)==list(z.epic)==list(original.epic)
    assert np.max(np.abs(x.limiting_r-original.limiting_r))<1.e-10
    sep=z[[k for k in z if k.endswith('_arcsec')]].min(axis=1)
    dup=z[[k for k in z if k.endswith('_duplicate')]].any(axis=1)
    bad=z[list(meta['guards'])].any(axis=1)
    ok=(~bad)&(~dup)&(sep>=315.+x['pad'])&x.prior.isna()&x.alternate_product.isna()&(x.two_min==0)
    assert (x.reserved_ok==ok).all()
    summary(x)
    return x.loc[ok].copy()


def main(pre,root):
    x,z,meta=extended(proposed(),pre,root)
    parent=root/'astra-exoplanets/habitable-zone'
    add(x,z,meta,'revisit',parent/'revisit/allocation.csv.gz',True,315.)
    add(x,z,meta,'temper',parent/'temper/roster.csv.gz',False,315.)
    add(x,z,meta,'UVES',root/'outer/uves/identities.csv',True,400.)
    x['nearest']=z[[name for name in z if name.endswith('_arcsec')]].min(axis=1)
    x['duplicate']=z[[name for name in z if name.endswith('_duplicate')]].any(axis=1)
    x['outside']=z[list(meta['guards'])].any(axis=1)
    x['reserved_ok']=x.pass_guard&(~x.duplicate)&(~x.outside)&(x.nearest>=315.+x['pad'])
    meta.update(label='Additional blocked K2SFF directions. No flux authorization.',
        policy='One geometric TESS sector with joint proxy through 2.5 Earth radii, or multiple with proxy above 2.0 through 2.5. Block19 guard plus active revisit, temper and UVES. Exact identity and 315 arcsec plus motion. UVES uses 400 arcsec.',
        before_extra=int(x.pass_guard.sum()),accepted=int(x.reserved_ok.sum()))
    emit(NEW/'candidates.csv.gz',x);emit(NEW/'overlaps.csv.gz',z)
    pin(NEW/'provenance.json',(json.dumps(meta,indent=2)+'\n').encode())
    select()


if __name__=='__main__':
    if len(sys.argv)==1:select()
    else:main(Path(sys.argv[1]),Path(sys.argv[2]))
