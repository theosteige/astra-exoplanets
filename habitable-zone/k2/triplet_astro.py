"""Independent Gaia positions and 2MASS identifiers, catalog metadata only."""
from pathlib import Path
import pandas as pd
import numpy as np
import sys,json
import host_cones as h
from block19_catalog import read,pin
from serendip_power import hz,empirical,sensitivity
from serendip_astro import RUN as PARENT
from reseed_plan import match
from acquire import sha,stamp
from rank_k2 import bounds
ROOT=Path('design/triplet')
NAMES=('211332457','211966106','212107264')
BANDS=['j','h','k']


def roster():
    x=read(PARENT/'guarded.csv')
    a=x[x.epic.isin(NAMES)].copy().reset_index(drop=True)
    assert tuple(a.epic)==NAMES
    a=a.rename(columns=dict(ra='ra00',dec='dec00',plx='tic_plx',logg='tic_logg',color='tic_color',nearest='nearest_guard'))
    a['ra']=a.ra16;a['dec']=a.dec16
    return a

def query(online=False):
    a=roster();h.OUT=ROOT/'catalogs'
    if online:h.OUT.mkdir(exist_ok=True,parents=True)
    h.CATALOGS['dr3']=('https://dc.g-vo.org/tap/sync','gaia.dr3lite',
        'source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,phot_g_mean_mag,phot_rp_mean_mag,phot_bp_mean_mag,ruwe,astrometric_excess_noise,phot_bp_rp_excess_factor,visibility_periods_used')
    h.CATALOGS['m2']=(h.CATALOGS['w2'][0],'fp_psc','designation,ra,dec,j_m,j_cmsig,h_m,h_cmsig,k_m,k_cmsig,ph_qual,cc_flg,rd_flg,bl_flg')
    f=h.get('dr3',a,0,online)
    print('Gaia',len(f),f.epic.nunique(),flush=True)
    f['bp_rp']=f.phot_bp_mean_mag-f.phot_rp_mean_mag
    for k in ('ipd_frac_multi_peak','teff','tentative_parallax_bias','ipd_gof_harmonic_amplitude',
              'unreliable_astrometry','unreliable_g_photometry','logg','ag'):f[k]=np.nan
    q=match(a,f).rename(columns={'ra175':'ra2016','dec175':'dec2016','pmra4':'pmra3','pmdec4':'pmdec3','g4direct':'g3direct'})
    q=q.drop(columns=['unreliable_astrometry','unreliable_g','ipd','g4teff','ag','logg','bias','harm'])
    z=hz(q,f)
    print(z[['epic','G','color','nearest','min_dg','flux8','flux13','flux24','flux36','ruwe','plx','absK','t','mass','r','prv','pem']].round(3).to_string(index=False),flush=True)
    ir=[]
    for tag in ('m2','w2'):
        rows=[]
        for i in range(len(a)):
            y=h.get(tag,a.iloc[i:i+1],i,online)
            rows.append(y)
            print(tag,i,len(y),flush=True)
        ir.append(pd.concat(rows,ignore_index=True))
    return z,f,ir

def solve(online=False):
    z,f,ir=query(online)
    rows=[]
    for w in z.itertuples():
        q=dict(epic=w.epic)
        for tag,catalog,epoch,mag in zip(('tm','wise'),ir,(2000.,2010.5),('k_m','w1mpro')):
            v=catalog[catalog.epic==w.epic].copy()
            dx=(v.ra-w.ra2016)*3600*np.cos(np.deg2rad(w.dec2016))-(epoch-2016.)*w.pmra3/1000.
            dy=(v.dec-w.dec2016)*3600-(epoch-2016.)*w.pmdec3/1000.
            v['sep']=np.hypot(dx,dy)
            v=v.sort_values('sep')
            assert len(v)
            h0=v.iloc[0];n=v.iloc[1:].copy()
            q.update({tag+'_sep':h0.sep,tag+'_nearest':n.sep.min(),tag+'_delta13':(n.loc[n.sep.lt(13.),mag]-h0[mag]).min(),
                      tag+'_id':h0.designation,tag+'_grade':h0.ph_qual,tag+'_flags':h0.cc_flg if tag=='tm'else h0.cc_flags})
            if tag=='tm':
                q.update(nearIR=bool(h0.sep<1.2 and h0.designation==w.TWOMASS and abs(h0.k_m-w.Kmag)<.04),
                         J=h0.j_m,H=h0.h_m,K=h0.k_m,Kerr=h0.k_cmsig,blend_code=h0.bl_flg,read=h0.rd_flg)
            else:q.update(W1=h0.w1mpro,W2=h0.w2mpro)
        rows.append(q)
    out=z.merge(pd.DataFrame(rows),on='epic')
    print(out[['epic','tm_sep','tm_grade','tm_flags','tm_id','nearIR','J','H','K','Kerr','wise_sep','wise_grade','W1','W2']].round(3).to_string(index=False))
    return out

if __name__=='__main__':
    out=solve('--online'in sys.argv)
    pin(ROOT/'static.csv',out.to_csv(index=False,float_format='%.14g',lineterminator='\n').encode())
