"""Resolve C5+C18 target identity and rank a static sample before access."""
import json,sys
from pathlib import Path
import pandas as pd
import numpy as np
from rank_k2 import bounds
from reseed_catalog import DEST,save,read,D
from reseed_astrometry import collect


def match(x,y):
    output=[]
    for a in x.itertuples():
        f=y[y.epic==a.epic].copy()
        if not len(f):
            output.append(dict(epic=a.epic,resolved=False));continue
        f['sep']=np.minimum.reduce([np.hypot(
            (f.ra-a.ra)*3600.*np.cos(np.deg2rad(a.dec))-f.pmra.fillna(0)*dt*.001,
            (f.dec-a.dec)*3600.-f.pmdec.fillna(0)*dt*.001)for dt in (0.,1.5,17.5)])
        f['dm']=abs(f.phot_g_mean_mag-a.GAIAmag)
        f['direct']=f.source_id==a.Gaia
        f=f.sort_values(['direct','sep'],ascending=[False,True])
        b=f.iloc[0]
        ok=(b.direct and b.sep<=1.2)or(b.sep<=.50 and (f.sep<=1.).sum()==1 and b.dm<=.65)
        ok=ok and b.dm<.90
        v=f.iloc[1:].copy()
        v['d']=np.hypot((v.ra-b.ra)*3600.*np.cos(np.deg2rad(b.dec)),(v.dec-b.dec)*3600.)
        v['delta']=v.phot_g_mean_mag-b.phot_g_mean_mag
        row=dict(epic=a.epic,resolved=ok,source_id=b.source_id,sep=b.sep,G=b.phot_g_mean_mag,dG_tic=b.dm,
                 g4direct=b.direct,color=b.bp_rp,plx_raw=b.parallax,eplx=b.parallax_error,bias=b.tentative_parallax_bias,
                 ra175=b.ra,dec175=b.dec,pmra4=b.pmra,pmdec4=b.pmdec,
                 nearest=v.d.min(),within8=len(v[v.d<8.]),within21=len(v[v.d<21.]),
                 min_dg=v[v.d<21.].delta.min(),within5=v[v.d<5.].delta.min(),ipd=b.ipd_frac_multi_peak,ruwe=b.ruwe,
                 unreliable_g=bool(b.unreliable_g_photometry),unreliable_astrometry=bool(b.unreliable_astrometry),
                 g4teff=b.teff,ag=b.ag,logg=b.logg,harm=b.ipd_gof_harmonic_amplitude)
        output.append(row)
    return x.merge(pd.DataFrame(output),on='epic',validate='one_to_one')


def revised(q):
    for k in ('t','mass','r','lum','prv','prg','pmg','pem','dur_h'):
        q['old_'+k]=q[k]
    q['plx']=q.plx_raw-q.bias.fillna(0.)
    k=q['abs_k']=q.Kmag+5.*np.log10(q.plx.where(q.plx>0)/100.)
    good_ir=k.between(4.6,9.9)
    q['calibration']=np.where(good_ir,'MKs','TIC')
    seq=json.loads((D/'nearby/sources.json').read_bytes())['temperature']['MK_Teff']
    kb,tb=np.array(seq).T
    q['t_mk']=np.interp(k,kb,tb)
    q['t_ir']=np.where(k<5.15,q['t'],q.t_mk)
    m=10.**np.polynomial.polynomial.polyval(k-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
    r=1.9515-.3520*k+.0168*k*k
    q['r']=np.where(good_ir,r,q['r'])
    q['mass']=np.where(good_ir,m,q.mass)
    q['t']=np.where(good_ir,q.t_ir,q['t'])
    q['lum']=q.r**2*(q.t/5772.)**4
    for j,name in enumerate(('prv','prg','pmg','pem')):
        q[name]=[365.256*(l/bounds(t)[j])**.75/mass**.5 for l,t,mass in zip(q.lum,q.t,q.mass)]
    q['dur_h']=1.815*q.r*(q.prg/q.mass)**(1./3.)
    q['earth_ppm']=1.e6/(109.076*q.r)**2
    q['noise_proxy']=np.hypot(95.,125.*10.**(.24*(q.mag-12.)))
    q['snr1']=q.earth_ppm/q.noise_proxy*np.sqrt((q.dur_h/.49)*(114./q.prg))
    q['flux_ok']=(q['flags'].isna()&q.blend.fillna(0.).lt(.5)&(q.within5.fillna(99.)>4.5)&
                  (q.min_dg.fillna(99.)>1.5)&(q.nearest.fillna(99.)>2.))
    q['astrometry_ok']=q.resolved&q.ruwe.lt(1.4)&q.ipd.le(3)&(q.eplx<.12*q.plx)&q.plx.gt(.4)&~q.unreliable_astrometry&~q.unreliable_g
    q['stellar_ok']=(good_ir|((q.route=='late')&k.between(3.6,4.6)))&q.color.between(1.05,4.9)&q.t.between(2600.,4920.)&q.r.between(.085,.85)&q.mass.between(.076,.93)
    q['period_ok']=q.prv.lt(112.)&q.snr1.gt(1.20)&q.mag.lt(17.85)
    q['selected']=q.flux_ok&q.astrometry_ok&q.stellar_ok&q.period_ok
    return q


def main(commit=False):
    a,b=collect(False);x=revised(match(a,b))
    print(x.groupby('route')[['resolved','g4direct','flux_ok','astrometry_ok','stellar_ok','period_ok','selected']].sum().to_string())
    print(x.groupby('route')[['abs_k','plx','sep','snr1','nearest','ruwe','prv','r']].median().round(3).to_string())
    print(x[x.selected].groupby('route')[['abs_k','r','prv','snr1']].median().round(2))
    print('Non-TIC parallax',sum(x.parallax.isna()&(x.route=='gap')&x.selected))
    print('Total',x.selected.sum(),'EPIC id changes',sum(x.selected&~x.g4direct))
    q=x[x.selected].copy()
    q['role']='discovery';q['external_use']='forbidden';q['c16_role']='reserved'
    q['input']='pdc';q.loc[q.route=='late','input']='latek'
    if commit:
        save('static.csv',x)
        headers='epic tid Gaia source_id tm_name ra dec pmra pmdec ra175 dec175 pmra4 pmdec4 route train test role input external_use c16_role t r mass lum prv prg pmg pem dur_h mag snr1 nearest ruwe ipd plx eplx minimum_arcsec'.split()
        save('sample.csv',q[headers])
    if not commit:x.to_csv("tmp/reseed_static.csv",index=False)


if __name__=='__main__':main('--save'in sys.argv)
