"""Gaia static checks for isolated K2 stars with named two-minute files."""
from pathlib import Path
import json,sys
import pandas as pd
import numpy as np
import host_cones as cones
from reseed_plan import match,revised
from relay_power import HERE,power
from block19_catalog import D,read


def compute(online=False):
    x=read(HERE/'disposition.csv')
    y=x[x.clear].sort_values('epic').copy().reset_index(drop=True)
    assert len(y)==16 and not y.alias_risk.any()and not y.tic_issue.any()
    y=y.rename(columns={'nearest':'guard_sep','plx':'tic_plx','ra':'ra00','dec':'dec00'})
    y['ra']=y.ra16;y['dec']=y.dec16
    y['route']='single'
    z=read(D/'stellar.csv')
    assert set(y.epic)<=set(z.epic)
    y['GAIAmag']=y.epic.map(z.set_index('epic').GAIAmag)
    url,table,cols=cones.CATALOGS['g4']
    cols+=',tentative_parallax_bias,ipd_gof_harmonic_amplitude,astrometric_excess_noise,unreliable_astrometry,unreliable_g_photometry,logg,ag'
    cones.CATALOGS['rs']=(url,table,cols)
    cones.OUT=D/'relay/gaia'
    if online:cones.OUT.mkdir(parents=True,exist_ok=True)
    catalog=cones.get('rs',y,0,online)
    print('Static targets',len(y),'DR4 sources',len(catalog),flush=True)
    q=revised(match(y,catalog))
    q['usable']=(q.selected&q.prior.isna()&~q.dgaia&~q.d2mass&q.archived_planets.isna()&q.catalog_alert.isna()&
                 (q.pm_sep<2.)&q.blend.le(.2)&(abs(q.old_r/q.r-1.)<.2))
    q.to_csv(HERE/'static.csv',float_format='%.14g',index=False)
    fields=['epic','tid','n_short','tm','old_r','r','prv','plx','sep','nearest','ruwe','ipd','blend','selected','usable']
    print(q[fields].round(3).to_string(index=False))
    files=read(HERE/'tess.csv')
    choices=pd.DataFrame([w for r in q[q.usable].itertuples()for w in power(r,files)])
    if not len(choices):return
    choices.to_csv(HERE/'geometry.csv',float_format='%.14g',index=False)
    best=choices[(choices.n<choices.n_sector)|(choices.n_sector==1)].sort_values(['ranking','n'],ascending=[False,True]).drop_duplicates('epic')
    best.to_csv(HERE/'preferred.csv',float_format='%.14g',index=False)
    print(best[['epic','tid','r','tm','prv','test','discovery','reserve','k2_rocky','k2_small','strict_rocky','multi_rocky']].round(3).to_string(index=False))


if __name__=='__main__':compute('--online'in sys.argv)
