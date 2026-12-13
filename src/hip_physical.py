"""Derived quantities conditional on target, negligible dilution, orbit and RV model.
Propagate independent posterior draws of stellar inputs / photometry and
conditional likelihood samples of K. No mass-radius prior or multiplicity boost.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.constants import GM_earth,GM_sun,R_sun,R_earth,G,L_sun,au,sigma_sb
from scipy.special import ndtr,ndtri
OUT=Path('results/hip8152')
DEST=OUT/'physical'
def K_to_gm(k,pday,e,sini,ms):
    gm=GM_sun.value*ms
    # Invert the single-lined spectroscopic binary mass function.
    a=k*np.cbrt(pday*86400./(2.*np.pi*gm))*np.sqrt(1.-e*e)/sini
    q=a.copy()
    for j in range(6):q=a*(1.+q)**(2./3.)
    test=(2*np.pi*gm/(pday*86400))**(1./3.)*q*sini/((1.+q)**(2./3.)*np.sqrt(1-e*e))
    np.testing.assert_allclose(k,test,rtol=1e-9,atol=1e-9)
    return q*gm
def chain(name):
    paths=sorted((OUT/'chains').glob(f'{name}_rep*.parquet'))
    assert len(paths)==4
    return pd.concat([pd.read_parquet(p,columns=['t0','p','k','impact','M','R','depth_ppm','dur','u','v','ingmin','Rp','rho_circ']) for p in paths],ignore_index=True)
def draw(s,rv,seed=410177,n=120000):
    rng=np.random.default_rng(seed)
    r=pd.read_parquet(OUT/rv)
    if 'mu' in r:r=r.rename(columns={'mu':'mean'})
    # Equal-weight signed posterior mixture, conditional on positive K.
    w=ndtr(r['mean'].values/r.sd.values)
    j=rng.choice(len(r),n,p=w/w.sum())
    cc=r.iloc[j]
    K=cc['mean'].values+cc.sd.values*ndtri(1.-rng.random(n)*w[j])
    a=s.iloc[rng.integers(0,len(s),n)].reset_index(drop=True)
    P=a.p.values;R=a.R.values*R_sun.value;M=a.M.values
    e=cc.eL.values if 'eL' in cc else 0.
    # Approximate conjunction. The very small impact correction has negligible effect on K.
    f=(1.-e*e)/(1.+e*np.sin(cc.wL.values)) if 'wL' in cc else 1.
    ar0=np.cbrt((GM_sun.value*M)*(P*86400./(2.*np.pi))**2)
    cosi=a.impact.values*R/ar0/f
    sini=np.sqrt(1.-cosi*cosi)
    gmp=K_to_gm(K,P,e,sini,M)
    ar=np.cbrt((GM_sun.value*M+gmp)*(P*86400./(2.*np.pi))**2)
    rpl=a.k.values*R
    a['Rp_earth']=rpl/R_earth.value
    a['K_ms']=K
    a['Mp_earth']=gmp/GM_earth.value
    a['Mpsini_earth']=K_to_gm(K,P,e,1.,M)/GM_earth.value
    a['rho_g_cm3']=3.*gmp/(G.value*4.*np.pi*rpl**3)*1.e-3
    a['a_AU']=ar/au.value
    a['a_over_R']=ar/R
    a['i_geom_deg']=np.degrees(np.arccos(cosi))
    a['g_m_s2']=gmp/rpl**2
    x=rng.normal(size=n)
    lum=.8203+np.where(x<0.,.0073,.0090)*x
    a['flux_earth']=lum/a.a_AU**2/np.sqrt(1.-e*e)
    # Uniform, complete reradiation of the orbit-averaged absorbed flux.
    a['teq0_K']=(lum*L_sun.value/(16.*np.pi*ar**2*sigma_sb.value*np.sqrt(1.-e*e)))**.25
    a['teq03_K']=a.teq0_K*(1.-.30)**.25
    a['g_circ']=np.cbrt(a.rho_circ/(a.M/a.R**3))
    a['amplitude_uas']=a.a_AU*9787.149*gmp/(GM_sun.value*M+gmp)
    a['period_ratio_c']=P/19.60517
    a['beat_days']=1./abs(2./P-1./19.60517)
    a['dur_hours']=a.dur*24.
    a['area_ppm']=a.k**2*1e6
    np.testing.assert_allclose(a.Rp,a.Rp_earth,rtol=.00015)
    return a
def run():
    cases=['rv_bayes/gp_bc','rv_bayes/gp_bcs','rv_bayes/white_bc','rv_bayes/gp_Konly_bc','rv_bayes/gp_Vonly_bc',
           'rv_ecc/gp_060_bc','rv_ecc/gp_120_bc','rv_ecc/gp_ephem_060_bc','rv_bayes/coherent_bc']
    DEST.mkdir(exist_ok=True)
    s=chain('hybrid_gp_high')
    results=[]
    for name in cases:
        z=draw(s,name+'.parquet')
        if name==cases[0]:
            z.iloc[::6].to_csv(DEST/'draws.csv.gz',index=False,float_format='%.11g',compression={'method':'gzip','mtime':0})
        for par in z.columns:
            a,b,c,d,e=np.quantile(z[par],[.025,.16,.5,.84,.975])
            results.append(dict(case=name,par=par,median=c,lo=c-b,hi=d-c,q025=a,q975=e))
    q=pd.DataFrame(results)
    q.to_csv(DEST/'derived.csv',index=False)
    print(q[(q.case==cases[0])&q.par.isin(['Rp_earth','Mp_earth','K_ms','rho_g_cm3','flux_earth','a_AU','teq0_K','teq03_K','amplitude_uas','period_ratio_c','beat_days'])].round(5).to_string(index=False))
    print(q[q.par=='Mp_earth'].round(3).to_string(index=False))
if __name__=='__main__':run()
