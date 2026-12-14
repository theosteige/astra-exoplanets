"""Static TESS geometry and K2SFF allocation for already censored light curves."""
from pathlib import Path
import gzip,json,sys
from collections import Counter
import numpy as np
import pandas as pd
from acquire import D,A,sha
from acquire_ext import LOCKS,ext_sample
from precision_catalog import tic_catalog
from nearby_catalog import pin
from host_inventory import geometry,highres

BASE=D/'blocked'
DEST=D/'block19'
OUT=Path('findings/block19')
PRE='e3aae334315e43c9a83ee3e4124c89498dbe2eb84776749ce2ceea51fc1bb76e'
LEDGER='8294d9bb9ac57a58a771a7ce6bf9dda478f885ba051115857f381e63921bd186'
IDS={'epic':str,'tid':str,'Gaia':str,'tic_gaia':str,'tm_name':str,'source_id':str}


def read(p):
    return pd.read_csv(p,dtype=IDS)


def emit(p,x):
    b=x.to_csv(index=False,float_format='%.14g',lineterminator='\n').encode()
    if p.suffix=='.gz':b=gzip.compress(b,compresslevel=6,mtime=0)
    pin(p,b)


def parent():
    assert LOCKS['blocked']==PRE and sha((BASE/'inputs.csv').read_bytes())==LEDGER
    assert len(ext_sample('blocked'))==8000
    q=json.loads((BASE/'inputs.json').read_bytes())
    assert q['split_sha256']==PRE and q['ledger_sha256']==LEDGER
    raw=read(BASE/'sample.csv')
    archive=read(BASE/'inputs.csv')
    assert len(archive)==len(raw)==8000
    x=raw.merge(archive,on='epic',validate='one_to_one')
    assert (x.train==x.code).all() and sum(x.kind=='paired11')==164 and sum(x.kind=='blocked')==7836
    return x


def screen(x):
    return (x.kind=='blocked')&~x.known&x['flags'].isna()&(x.prv<=25.)&(x.r<=.53)&(x.Tmag<=15.5)&(
        x.blend.fillna(1)<=.25)&(x.snr1>=1.7)&(x.rows_withheld>=500)&x.sha256.notna()&(
        x.raw_sha256_if_different.notna())&(x.raw_sha256_if_different!=x.sha256)


def static():
    raw=parent()
    x=raw[screen(raw)].copy().reset_index(drop=True)
    assert not x.tid.duplicated().any()
    tic=tic_catalog()
    y=tic[tic.tid.isin(x.tid)].copy()
    t=y[['tid','TWOMASS','GAIA','ra','dec','pmRA','pmDEC','plx','e_plx','Kmag','Jmag','GAIAmag',
         'e_rad','e_Teff','disposition','duplicate_id','TeffFlag','gaiabp','gaiarp']].copy()
    t=t.rename(columns={'pmRA':'pmra','pmDEC':'pmdec','GAIA':'tic_gaia'})
    t.tic_gaia=t.tic_gaia.fillna('').astype(str)
    x=x.rename(columns={'ra':'ra_epic','dec':'dec_epic'}).merge(t,on='tid',how='left',validate='one_to_one')
    assert len(t)==len(x)and x.ra.notna().all() and x.dec.notna().all()
    x['sep_pm']=np.minimum.reduce([np.hypot((x.ra_epic-x.ra)*3600.*np.cos(np.deg2rad(x.dec))-u*x.pmra.fillna(0)/1000.,
           (x.dec_epic-x.dec)*3600.-u*x.pmdec.fillna(0)/1000.)for u in (-16.,-.5,0.,4.,10.,16.)])
    x['imaging']=x.tid.map(highres())
    x['mk']=x.Kmag+5*np.log10(x.plx)-10.
    x['rk']=1.9515-.352*x.mk+.0168*x.mk*x.mk
    x['mk_mass']=10**np.polynomial.polynomial.polyval(x.mk-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
    x['delta_r']=np.abs(x.r/x.rk-1.)
    x['delta_mass']=np.abs(x.mass/x.mk_mass-1.)
    x['stellar_ok']=(x.Gaia==x.tic_gaia)&x.Gaia.notna()&(x.tm_name.str.split('J').str[-1]==x.TWOMASS)&(
        x.disposition.isna()|x.disposition.eq(''))&x.duplicate_id.isna()&x.pmra.notna()&x.pmdec.notna()&(
        x.plx>0.)&(x.e_plx/x.plx<.12)&(x.sep_pm<1.25)&x.mk.between(4.6,9.9)&(
        x.delta_r<.20)&(x.delta_mass<.24)&x.t.between(2600.,3900.)&(x.e_rad/x.r<.18)
    print('Eligible static inputs',len(x),'stellar',x.stellar_ok.sum(),flush=True)
    emit(DEST/'potential.csv.gz',x)
    return x


def point(x):
    import tess_stars2px as tile
    f=geometry(x)
    assert not f.duplicated(['epic','sector']).any()
    meta=dict(routine='tess_stars2px_function_entry',sha256=sha(Path(tile.__file__).read_bytes()),
             epoch=2022.5,minimum=1,maximum=110,count=len(f),stars=int(f.epic.nunique()))
    emit(DEST/'footprint.csv.gz',f)
    pin(DEST/'engine.json',(json.dumps(meta,indent=2)+'\n').encode())
    print(meta,flush=True)


def preselect():
    x=read(DEST/'potential.csv.gz')
    f=read(DEST/'corrected.csv.gz')
    x['n']=x.epic.map(f.groupby('epic').size()).fillna(0).astype(int)
    x['sectors']=x.epic.map(f.groupby('epic').sector.apply(lambda s:' '.join(map(str,sorted(s)))))
    x['k2_earth']=x.snr1*np.sqrt(48./68.)
    x['tess_earth']=x.depth1*np.sqrt(x.dur_h*20.*x.n/x.prg)/np.hypot(60.,220.*10**(.255*(x.Tmag-10.)))/np.sqrt(1.+x.blend)
    x['limiting_r']=np.minimum(x.k2_earth/8.,x.tess_earth/3.5).replace(0.,np.nan)**-.5
    return x[x.stellar_ok&(x.n>=2)&(x.limiting_r<=2.0)].sort_values(['limiting_r','epic']).reset_index(drop=True)


if __name__=='__main__':
    if '--catalog'in sys.argv:static()
    if '--point'in sys.argv:point(read(DEST/'potential.csv.gz'))
    if '--count'in sys.argv:
        a=preselect()
        print(len(a),'pre-guard including',sum(a.limiting_r<=1.60),'nominal rocky,',sum(a.imaging.notna()),'imaged.')
        print(a[['epic','tid','n','prv','r','Tmag','limiting_r']].head().round(3).to_string(index=False))
