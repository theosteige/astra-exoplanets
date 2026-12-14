"""K2-only residual visits. Verify stellar identifications and static Gaia DR3 cones."""
from pathlib import Path
import shutil,sys,time
import numpy as np
import pandas as pd
import host_cones as h
from acquire import sha
from block19_catalog import emit,pin,read
from serendip_power import hz
RUN=Path('design/left19')
LOG=Path('findings/left19')
PROP='c1ce529d05a9db88e730eb61f6aa1b252e4823ebc044cb944cb0a39b0ff69fdf'
STAGE=Path('tmp/left')
FLOOR=12.25*2**30
VETO='204489514'

def stage():
    RUN.mkdir(parents=True,exist_ok=True)
    for k in ('directions.csv','power.csv','calibration.csv','guarded.csv','guard.csv','inputs.json','prior_tess.csv','prior_tess_roles.csv','prior_tess_receipts.csv','prior_tess_sources.json'):
        pin(RUN/k,(STAGE/k).read_bytes())

def candidates():
    assert sha((RUN/'directions.csv').read_bytes())==PROP
    d=read(RUN/'directions.csv');q=read(RUN/'power.csv')
    x=q[q.proposal].copy().set_index('epic',drop=False).loc[d.epic].reset_index(drop=True)
    assert len(x)==38 and x.idproof.all() and (x.tid==d.tid).all() and (x.Gaia==d.Gaia).all()
    y=pd.read_csv(RUN/'prior_tess.csv',dtype=str)
    assert y.forbidden.eq('ALL TESS').all()
    z=x[['epic','tid','Gaia','tm_name','ra','dec','ra16','dec16','pmra','pmdec','G','Kmag','Teff','mag','Tmag','visits','q16','q25','weighted16','weighted25','prv','pem','TESS_ID']].copy()
    z=z.rename(columns=dict(ra='ra00',dec='dec00',G='Gtic',prv='tic_prv',pem='tic_pem',Tmag='tm'))
    z['ra']=z.ra16;z['dec']=z.dec16
    z['dr3_reference']=y.set_index('epic').dr3_id.reindex(z.epic).to_numpy()
    return z

def query(online=False):
    a=candidates();a=a[a.epic.ne(VETO)].copy().reset_index(drop=True)
    assert len(a)==37
    h.OUT=RUN/'gaia'
    if online:h.OUT.mkdir(parents=True,exist_ok=True)
    h.CATALOGS['dr3']=('https://dc.g-vo.org/tap/sync','gaia.dr3lite',
        'source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag,phot_rp_mean_mag,phot_bp_mean_mag,ruwe,astrometric_excess_noise,phot_bp_rp_excess_factor,visibility_periods_used')
    records=[]
    for i in (0,19):
        if online:
            free=shutil.disk_usage('.').free
            assert free>FLOOR+300000,str(free)
        f=h.get('dr3',a.iloc[i:i+19],i,online)
        records.append(f)
        print('Static DR3',i,len(f),f.epic.nunique(),flush=True)
        if online:time.sleep(.5)
    f=pd.concat(records,ignore_index=True)
    assert f.epic.nunique()==len(a)
    return a,f

def identify(a,f):
    rows=[]
    for w in a.itertuples():
        c=f.loc[f.epic==w.epic].copy()
        c['sep']=np.hypot(3600.*(c.ra-w.ra16)*np.cos(np.deg2rad(w.dec16)),3600.*(c.dec-w.dec16))
        c=c.sort_values('sep')
        host=c.iloc[0];n=c.iloc[1:]
        nearest=n.sep.min()
        refer=w.dr3_reference if pd.notnull(w.dr3_reference)else w.Gaia
        missg=n[n.sep.lt(13.)&n.phot_g_mean_mag.isna()]
        ident=(host.source_id==refer and host.sep<.35 and abs(host.phot_g_mean_mag-w.Gtic)<.20 and
            np.hypot(host.pmra-w.pmra,host.pmdec-w.pmdec)<7.)
        rows.append(dict(epic=w.epic,source_id=host.source_id,resolved=ident,g3direct=(host.source_id==w.Gaia),
          ra2016=host.ra,dec2016=host.dec,pmra3=host.pmra,pmdec3=host.pmdec,sep=host.sep,plx_raw=host.parallax,
          eplx=host.parallax_error,color=host.phot_bp_mean_mag-host.phot_rp_mean_mag,G=host.phot_g_mean_mag,
          ruwe=host.ruwe,excess=host.astrometric_excess_noise,nvis=host.visibility_periods_used,nearest=nearest,
          min_dg=n.loc[n.sep.lt(24.),'phot_g_mean_mag'].min()-host.phot_g_mean_mag,unrated13=len(missg)))
    z=hz(a.merge(pd.DataFrame(rows),on='epic',validate='one_to_one'),f)
    z['field'] &= z.unrated13.eq(0)
    return z

if __name__=='__main__':
    if '--stage' in sys.argv:stage()
    z=identify(*query('--online' in sys.argv))
    cols='epic sep G color nearest flux13 ruwe absK t Teff mass r prv pem resolved star field astrom'.split()
    print(z[cols].round(3).to_string(index=False))
    emit(RUN/'static.csv',z)
