"""Static-only audit of fainter stars and systems with little predicted TESS leverage."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
import tess_stars2px as tile
from block19_catalog import DEST as ORIGINAL,D,BASE,read,emit,sha,pin,parent,tic_catalog,highres
from block19_geometry import projected
DEST=D/'faint19'


def screen(x):
    return (x.kind=='blocked')&~x.known&x['flags'].isna()&(x.prv<=25.)&(x.r<=.53)&(x.Tmag>15.5)&(
        x.blend.fillna(1)<=.25)&(x.snr1>=1.7)&(x.rows_withheld>=500)&x.sha256.notna()&(
        x.raw_sha256_if_different.notna())&(x.raw_sha256_if_different!=x.sha256)


def static():
    raw=parent()
    x=raw[screen(raw)].copy().reset_index(drop=True)
    assert len(x)==504 and not x.tid.duplicated().any()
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



def coverage():
    x=read(DEST/'potential.csv.gz')
    f=projected(x,22.5)
    assert not f.duplicated(['epic','sector']).any()
    meta=dict(algorithm='block19_geometry.projected',sha256=sha(Path(tile.__file__).read_bytes()),
             epoch=2022.5,minimum=1,maximum=110,count=len(f),stars=int(f.epic.nunique()))
    emit(DEST/'corrected.csv.gz',f)
    pin(DEST/'engine.json',(json.dumps(meta,indent=2)+'\n').encode())


def forecast():
    a=read(ORIGINAL/'potential.csv.gz')
    b=read(DEST/'potential.csv.gz')
    assert set(a.epic).isdisjoint(b.epic)
    x=pd.concat((a,b),ignore_index=True)
    assert x.epic.is_unique
    f=pd.concat([read(p/'corrected.csv.gz')for p in (ORIGINAL,DEST)],ignore_index=True)
    x['n']=x.epic.map(f.groupby('epic').size()).fillna(0).astype(int)
    x['sectors']=x.epic.map(f.groupby('epic').sector.apply(lambda s:' '.join(map(str,sorted(s)))))
    x['k2_earth']=x.snr1*np.sqrt(48./68.)
    x['tess_earth']=x.depth1*np.sqrt(x.dur_h*20.*x.n/x.prg)/np.hypot(60.,220.*10**(.255*(x.Tmag-10.)))/np.sqrt(1.+x.blend)
    x['limiting_r']=np.minimum(x.k2_earth/8.,x.tess_earth/3.5).replace(0.,np.nan)**-.5
    x['k2_per_transit']=x.snr1*np.sqrt(x.prg/68.)
    x['k2_internal']=x.snr1*np.sqrt(19./68.)
    x['interior_p']=np.minimum(1.,(19.-x.dur_h/24.-.5)/x.prg)
    x['internal_r']=np.minimum(x.k2_earth/9.,x.k2_internal/5.)**-.5
    x=x[x.stellar_ok & ((x.Tmag>15.5)|x.limiting_r.isna()|(x.limiting_r>2.5))].copy()
    x['joint']=x.limiting_r<=2.50
    x['K2_only']=(x.prg<27.)&(x.internal_r<=1.60)&(x.interior_p>.68)
    x['faint']=x.Tmag>15.5
    print(x.groupby(['faint','joint','K2_only']).size())
    z=x[x.joint|x.K2_only]
    print('faint N',x.faint.sum(),'faint multi',sum(x.faint&(x.n>=2)),'all proposed',len(z))
    print('RV below 13',sum(z.prv<13.),'RV below 10',sum(z.prv<10.),'multi',sum(z.n>=2),'none',sum(z.n==0),'imaged',sum(z.imaging.notna()))
    print('joint 1.6',sum(z.limiting_r<=1.6),'K2 1.6',sum(z.internal_r<=1.6),'K2 1.25',sum(z.internal_r<=1.25))
    return z.sort_values(['limiting_r','internal_r','epic']).reset_index(drop=True)


if __name__=='__main__':
    if '--capture' in sys.argv:static();coverage()
    forecast()
