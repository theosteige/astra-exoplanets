"""TIC preselection and static catalog retrieval only. No light curves."""
from pathlib import Path
import json,sys,time
import pandas as pd
import numpy as np
import host_cones as h
from reseed_plan import match
from rank_k2 import bounds
from serendip_guard import RUN as STAGE
RUN=Path("design/serendip")
from block19_catalog import read,D


def sample():
    q=read(RUN/'guarded.csv')
    p=q[q.clear&q.primary]
    a=q[q.clear&~q.primary&q.p_rv.lt(76.)&q.contratio.fillna(.21).lt(.2)&q.Tmag.le(13.3)]
    a=a.sort_values(['snr16','epic'],ascending=[False,True]).head(11)
    z=pd.concat([p,a],ignore_index=True).sort_values('epic').reset_index(drop=True)
    assert len(z)==64 and z.epic.is_unique
    z=z.rename(columns=dict(ra='ra00',dec='dec00',plx='tic_plx',logg='tic_logg',color='tic_color',nearest='nearest_guard'))
    z['ra']=z.ra16;z['dec']=z.dec16
    return z

def raw(online=False):
    f=sample()
    url,table,cols=h.CATALOGS['g4']
    cols+=',tentative_parallax_bias,ipd_gof_harmonic_amplitude,astrometric_excess_noise,unreliable_astrometry,unreliable_g_photometry,logg,ag'
    tag='sd' if '--dr4'in sys.argv else 'g3'
    if tag=='g3':
        h.CATALOGS[tag]=('https://dc.g-vo.org/tap/sync','gaia.dr3lite','source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag,phot_rp_mean_mag,phot_bp_mean_mag,ruwe,astrometric_excess_noise,phot_bp_rp_excess_factor,visibility_periods_used')
    else:h.CATALOGS[tag]=(url,table,cols)
    h.OUT=RUN/'gaia';h.OUT.mkdir(parents=True,exist_ok=True)
    stars=[]
    for i in range(0,len(f),16):
        a=h.get(tag,f.iloc[i:i+16],i,online)
        print('Static catalog',i,len(a),a.epic.nunique(),flush=True)
        stars.append(a)
        if online:time.sleep(.25)
    catalog=pd.concat(stars,ignore_index=True)
    if tag=='g3':
        catalog['bp_rp']=catalog.phot_bp_mean_mag-catalog.phot_rp_mean_mag
        for k in ('ipd_frac_multi_peak','teff','tentative_parallax_bias','ipd_gof_harmonic_amplitude',
                  'unreliable_astrometry','unreliable_g_photometry','logg','ag'):
            catalog[k]=np.nan
    out=match(f,catalog)
    if tag=='g3':
        out=out.rename(columns={'ra175':'ra2016','dec175':'dec2016','pmra4':'pmra3','pmdec4':'pmdec3','g4direct':'g3direct'})
        out=out.drop(columns=['unreliable_astrometry','unreliable_g','ipd','g4teff','ag','logg','bias','harm'])
    return out,catalog

def main():
    a,f=raw('--online' in sys.argv)
    print('Resolved',int(a.resolved.sum()),'out of',len(a),flush=True)
    STAGE.mkdir(exist_ok=True,parents=True)
    a.to_csv(STAGE/('matched.csv'if '--dr4'in sys.argv else 'matched3.csv'),index=False,float_format='%.14g')
    print(a[['epic','tid','primary','resolved','G','rm','nearest','ruwe']].sort_values('rm').round(3).head(12).to_string(index=False))

if __name__=='__main__':main()
