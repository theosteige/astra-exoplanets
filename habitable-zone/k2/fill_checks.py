"""Preflight metadata and direction checks for the strongest FFI-only projections."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
import host_cones as cones
from block19_catalog import read,emit,sha,pin,D
from fill_power import ROOT,census
from reseed_plan import match,revised
from nearby_catalog import guard,sph
from reseed_catalog import AGES
from scipy.spatial import cKDTree
OUTER='233193964 118608254 200385493 124279525 147670988 352617553'.split()
EPICS='211888613 212814793 211340285 211377299 212459441 212663784 212789481 212560979 211407372 211333934'.split()


def prep():
    fields=census()
    path=Path('../outer/outerrv/local.csv')
    a=pd.read_csv(path,dtype=str)
    a=a[a.tic.isin(OUTER)].copy()
    assert set(a.tic)==set(OUTER)
    for k in ('ra16','dec16','pmra','pmdec'):a[k]=pd.to_numeric(a[k])
    shifted=[]
    for dt in (-16.,0.,1.5,6.5,11.,13.):
        b=a.copy()
        b.ra16+=dt*a.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(a.dec16)))
        b.dec16+=dt*a.pmdec.fillna(0.)/3.6e6
        shifted.append(b)
    sec,duplicates,bad=guard(fields,pd.concat(shifted,ignore_index=True),(None,'tic','source_id','ra16','dec16'),400.,AGES)
    assert not duplicates.any()and not bad.any()
    dis=dict(source='outer/outerrv/local.csv',tic=OUTER,sha256=sha(path.read_bytes()),n=len(fields),closest=float(sec.min()),guard=400)
    pin(ROOT/'outerrv.json',(json.dumps(dis,indent=2)+'\n').encode())
    fields['outer_sep']=sec
    x=fields[fields.epic.isin(EPICS)].copy().sort_values('epic').reset_index(drop=True)
    assert len(x)==10
    coords=sph(x,'ra16','dec16')
    sep=cKDTree(coords).query(coords,k=2,workers=1)[0][:,1]
    x['cross_sep']=np.rad2deg(2.*np.arcsin(sep/2.))*3600.
    assert (x.cross_sep>400.).all()
    keys='epic tid Gaia tm_name tic_gaia ra16 dec16 pmra pmdec tm t r mass lum train test geom origin nearest cross_sep outer_sep'.split()
    emit(ROOT/'ten.csv',x[keys])
    print('Outer',sec.min(),'Selected',x.cross_sep.min(),'SHA',sha((ROOT/'ten.csv').read_bytes()),flush=True)
    return x


def gaia(online=False):
    x=prep()
    y=x.rename(columns={'nearest':'guard_sep','plx':'tic_plx','ra':'ra00','dec':'dec00'})
    y['ra']=y.ra16;y['dec']=y.dec16
    y['route']='single'
    z=read(D/'stellar.csv')
    assert set(y.epic)<=set(z.epic)
    y['GAIAmag']=y.epic.map(z.set_index('epic').GAIAmag)
    url,table,cols=cones.CATALOGS['g4']
    cols+=',tentative_parallax_bias,ipd_gof_harmonic_amplitude,astrometric_excess_noise,unreliable_astrometry,unreliable_g_photometry,logg,ag'
    cones.CATALOGS['rs']=(url,table,cols)
    cones.OUT=ROOT/'gaia'
    if online:cones.OUT.mkdir(parents=True,exist_ok=True)
    cat=cones.get('rs',y,0,online)
    q=revised(match(y,cat))
    q['usable']=(q.selected&q.prior.isna()&~q.dgaia&~q.d2mass&q.archived_planets.isna()&q.catalog_alert.isna()&
                 (q.pm_sep<2.)&q.blend.le(.2)&(abs(q.old_r/q.r-1.)<.2))
    emit(ROOT/'static.csv',q)
    keys='epic tid source_id tm old_r r prv plx sep nearest ruwe ipd blend selected usable'.split()
    print(q[keys].round(3).to_string(index=False))


if __name__=='__main__':
    if '--prepare'in sys.argv:prep()
    else:gaia('--online'in sys.argv)
