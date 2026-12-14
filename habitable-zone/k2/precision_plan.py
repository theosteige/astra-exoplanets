"""Define a sensitive subset of the previously assigned external-test roster."""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from acquire import sha, stamp, D
from acquire_ext import LOCKS, ext_sample
from nearby_catalog import sph, pin
from precision_catalog import OUT, SRC, OPTICS, save, table

TRIALS=Path('findings/phase_checks/trials.json')


def choose():
    ext_sample('external')
    m=table(SRC/'sample.csv').merge(table(OUT/'guards.csv'),on='epic',validate='one_to_one')
    m=m.merge(table(OUT/'tic.csv'),on=['epic','tid'],suffixes=('_epic',''),validate='one_to_one')
    im=table(OUT/'imaging.csv')
    opt=im[im['Image Type'].str.lower().str.strip().isin(OPTICS)]
    m['imaging']=m.tid.isin(opt['TIC ID'])
    pos=table(OUT/'positions.csv')
    m['n_geom']=m.epic.map(pos.groupby('epic').sector.nunique()).fillna(0).astype(int)
    m['geometry']=m.epic.map(pos.groupby('epic').sector.agg(lambda s:' '.join(map(str,sorted(set(s)))))).fillna('')
    # Equal TESS transit counts are a ranking proxy. A sector of FFI coverage
    # without indexed two-minute targeting receives 40% of the nominal weight.
    snr=m.depth1*np.sqrt(m.dur_h*20./m.prg)/np.hypot(60.,220.*10**(.255*(m.Tmag-10.)))
    m['z_tess']=snr*np.sqrt(m.TESS)
    m['z_geometry']=snr*np.sqrt(m.TESS+.40*np.maximum(m.n_geom-m.TESS,0))
    m['reach']=np.maximum(np.sqrt(8./m.snr1), np.sqrt(4./m.z_tess))
    m['reach_geo']=np.maximum(np.sqrt(8./m.snr1), np.sqrt(4./m.z_geometry))
    old=set(str(x['epic'])for x in json.loads(TRIALS.read_bytes()))
    # Also protect the two non-novel cases under their explicit aliases.
    old.update({'247458708','234047086'})
    near=np.maximum(m.TESS,m.n_geom)
    multi=(m.TESS>=2)
    bright=(m.reach<=1.6)
    geom=(m.reach_geo<=2.25)&(near>=2)
    badnames=np.array([bool(v) and v not in name for v,name in zip(m.TWOMASS,m.tm_name)])
    parallax=pd.to_numeric(m.plx,errors='coerce')
    ep=pd.to_numeric(m.e_plx,errors='coerce')
    m['stellar_tier']='parallax'
    mk=(m.origin=='triage_MK')&(parallax>10.*ep)&(m.reach_geo<=1.6)
    # Missing TIC parallax is a discovery risk, not by itself proof of a giant.
    proxy=parallax.isna() & m.origin.isin(['TIC','HU']) & (m.reach_geo<=2.25) & (m.lumclass=='DWARF')
    m.loc[proxy,'stellar_tier']='catalog_only'
    m.loc[mk,'stellar_tier']='absolute_K'
    veto=[
        ('overlap',m.geometric_exclusion),
        ('previous',m.known|(m.public_index!='')|m.PS_ID|(m.PS_arcsec<75.)|m.epic.isin(old)),
        ('identity',(m.Gaia=='')|(m.Gaia!=m.tic_gaia)|(m.duplicate_id!='')|(m.disposition!='')|
                    (m.sep_pm>=3.)|badnames|m.tid.duplicated(False)|m.Gaia.duplicated(False)),
        ('stellar',(m['flags']!='')|((m.lumclass!='DWARF')&~mk)|~m.r.between(.075,.55)|
                   ~m.mass.between(.075,.70)|~m.t.between(2600.,3900.)|(~(parallax>5.*ep)&~proxy)|
                   (pd.to_numeric(m.contratio,errors='coerce').fillna(0.)>.30)),
        ('period',m.prv>36.),
        ('sensitivity',~(bright|geom|((m.reach<=2.5)&multi)|((m.reach<=2.25)&(m.prv<22.))|
                         (m.imaging&(m.reach_geo<=2.6)))),
    ]
    reason=np.full(len(m),'',dtype=object)
    for label,bad in veto:
        reason[(reason=='')&np.asarray(bad,dtype=bool)]=label
    m['reason']=reason
    m['priority']=2.*bright+1.2*multi+.4*(near>=2)+1.*m.imaging-np.log(m.reach_geo)+.1*np.log(m.snr1)
    m=m.sort_values(['priority','epic'],ascending=[False,True]).reset_index(drop=True)
    tree=cKDTree(sph(m,'ra','dec'))
    for j in range(len(m)):
        if m.at[j,'reason']:
            continue
        for k in tree.query_ball_point(tree.data[j],300./206264.806):
            if k>j and not m.at[k,'reason']:
                m.at[k,'reason']='self_pair'
    q=m[m.reason==''].copy()
    q['pmin']=np.maximum(1.7,q.prv*.82)
    q['pmax']=np.minimum(75.,q.pem*1.23)
    q['science_role']='exploratory_K2_discovery'
    q['reserve']='all_external'
    q.loc[q.train==112,'reserve']='111_and_all_external'
    q.loc[q.train==102,'reserve']='101_and_all_external'
    names=('epic tid Gaia tm_name ra dec pmra pmdec camp train test science_role reserve stellar_tier origin '
           'TESS first_tess last_tess n_geom geometry imaging t r mass lum mag Tmag blend '
           'prv prg pmg pem dur_h pmin pmax depth1 snr1 z_tess z_geometry reach reach_geo priority').split()
    return q[names],m[['epic','reason','imaging','n_geom','reach','reach_geo','priority']]


def positives():
    f=table(D/'everest/sample.csv')
    q=f[f.control!=''].copy()
    assert len(q)==12
    q['train']=q.train.astype(str).str.split().str[0]
    q['science_role']='positive_control_only'
    q['reserve']='no_new_epoch'
    q['pmin']=1.27
    q['pmax']=78.
    return q[['epic','tid','train','control','science_role','reserve','pmin','pmax','r','mass','t','lum','dur_h','prv','prg','pmg','pem']]


def main():
    cohort,reasons=choose()
    c=positives()
    save('sample.csv',cohort)
    save('audit.csv',reasons)
    save('controls.csv',c)
    print('Science',len(cohort),'controls',len(c),'vetoes',Counter(reasons.reason),flush=True)
    print('2min multiple',sum(cohort.TESS>=2),'geometry multiple',sum(cohort.n_geom>=2),
          'either',sum(np.maximum(cohort.TESS,cohort.n_geom)>=2),'rocky sensitivity',sum(cohort.reach<=1.6),
          'imaging',sum(cohort.imaging),'campaigns',Counter(cohort.train),flush=True)


if __name__=='__main__':
    main()
