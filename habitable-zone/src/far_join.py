"""Static triage only. Link TIC positions to DR3, recompute HZ and power.
No prior photometry is used apart from catalog magnitudes and the old
discovery-only sample used to model noise as a function of magnitude.
"""
import numpy as np,pandas as pd
import json,sys
from pathlib import Path
from far_catalog import WORK,ROOT,dig
from far_gaia import choose
from far_screen import guard
import stellar_screen as st

def combine(n):
    x=choose(n)
    d=pd.read_parquet(WORK/f'neighbors{n}.parquet')
    z=d.merge(x[['tic','ra16','dec16','sid','GAIAmag','tmag']],on='tic')
    z['rho']=np.hypot((z.ra-z.ra16+180.)%360.-180.,0.)*np.cos(np.deg2rad(z.dec16))
    z['rho']=3600*np.hypot(z.rho,z.dec-z.dec16)
    z['dG']=z.phot_g_mean_mag-z.GAIAmag
    z['idok']=z.source_id==z.sid
    z['trust']=(z.idok&(z.rho<3.)&(z.dG.abs()<.80))|((z.rho<1.0)&(z.dG.abs()<.45))
    z=z.sort_values(['tic','trust','idok','rho'],ascending=[True,False,False,True])
    primary=z.drop_duplicates('tic').set_index('tic')
    z['dG']=z.phot_g_mean_mag-z.tic.map(primary.phot_g_mean_mag)
    z['sep']=3600.*np.hypot(((z.ra-z.tic.map(primary.ra)+180.)%360.-180.)*np.cos(np.deg2rad(z.dec16)),z.dec-z.tic.map(primary.dec))
    # Relative color correction for ranking only. Unknown sources
    # can be up to 1.6 mag redder in T than G in the approximate screen.
    z['bp_rp']=z.phot_bp_mean_mag-z.phot_rp_mean_mag
    z['estT']=z.phot_g_mean_mag-np.interp(z.bp_rp.fillna(3.6),[-.5,0.,.85,1.6,2.5,3.5,4.8],[-.2,.0,.36,.66,.99,1.37,1.81])
    z['light']=10.**(-.4*(z.estT-z.tmag))
    nb=z[z.source_id!=z.tic.map(primary.source_id)].copy()
    nb['potential']=np.clip(nb.light,0.,1.e4)*np.exp(-.5*(nb.sep/20.)**2)
    r=primary[['source_id','ra','dec','pmra','pmdec','parallax','parallax_error','ruwe','astrometric_excess_noise','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','phot_bp_rp_excess_factor','rho','trust','idok']].rename(columns={'source_id':'dr3','ra':'ra3','dec':'dec3','pmra':'pma3','pmdec':'pmd3'})
    r['close']=nb.groupby('tic').sep.min()
    r['sep5']=nb[nb.dG<5].groupby('tic').sep.min()
    r['leak']=nb.groupby('tic').potential.sum()
    r[['close','sep5']]=r[['close','sep5']].fillna(50.)
    r['leak']=r.leak.fillna(0.)
    a=x.join(r,on='tic',validate='one_to_one')
    a['pool']=n
    a['match']=a.trust.eq(True)
    a['mk3']=a.Kmag-10+5*np.log10(a.parallax.where(a.parallax>0))
    a['c3']=a.phot_bp_mean_mag-a.phot_rp_mean_mag
    ok=(a.parallax/a.parallax_error>7)&a.mk3.between(4.6,9.97)&(a.e_Kmag<.13)&a['match']
    a['old_r']=a.rad
    a['old_z']=a.z1
    a['old_m']=a.mass
    a['update']=ok
    a['rad']=np.where(ok,st.radii(a.mk3),a.rad)
    a['mass']=np.where(ok,st.masses(a.mk3),a.mass)
    a['lum']=a.rad**2*(a.ts/5772)**4
    for key,s in zip(['prv','prg','pmg','pem'],st.hz_bound(a.ts.to_numpy())):
        a[key]=365.256*(a.lum/s)**.75/np.sqrt(a.mass)
    a['d1']=1.e6/(109.076*a.rad)**2
    a['td']=24*.07562*a.rad*(a.prg/a.mass)**(1/3)
    a['z1']=a.d1/a.sig*np.sqrt(a.neff*19./a.prg*.8*a.td)
    a['z1_short']=a.z1*np.sqrt(a.n/a.neff)
    a['r10']=np.sqrt(10./a.z1)
    a['clear']=(a['match']&ok&a.c3.between(1.55,5.0)&(a.ruwe<1.45)&(a.sep5>4)&(a.leak<.48)&a.rad.between(.08,.57)&a.mass.between(.065,.66)&(a.contratio.fillna(.05)<.4))
    a['plausible']=a['match']&(a.close>=1.)&(a.sep5>2.)&(a.leak<.7)&(a.ruwe.fillna(2.)<3.)&a.rad.between(.075,.59)&(a.astrometric_excess_noise<4.)
    for k,j in [('ra16','ra3'),('dec16','dec3'),('pmra','pma3'),('pmdec','pmd3')]:
        a[k]=a[j].where(a['match']).fillna(a[k])
    a.loc[a['match'],'source_id']=a.dr3
    a['kic']=pd.to_numeric(a.kic,errors='coerce').astype('Int64')
    return a
def run(ns):
    groups=[]
    for n in ns:
        a=combine(n)
        print('n',n,len(a),a['match'].sum(),'clear',a.clear.sum(),'plausible',a.plausible.sum(),flush=True)
        for flag in ['clear','plausible']:
            q=a[a[flag]].sort_values('z1',ascending=False)
            print(flag,{z:int(sum(q.z1>z))for z in [1.,1.25,1.6,2.5,3.91,7.]},'max',q.z1.max(),flush=True)
        groups.append(a)
    a=pd.concat(groups,ignore_index=True)
    assert a.tic.is_unique
    tag=''.join(map(str,ns))
    info=dict(mode=tag)
    a['guard_orig']=a.guard
    a=guard(a,info)
    a['ok']=~a.known&(a.guard>315)&~a.catalogued
    a.sort_values('z1',ascending=False).to_parquet(WORK/f'joined{tag}.parquet',index=False)
    (WORK/f'grd{tag}.json').write_text(json.dumps(info,indent=1)+'\n')
if __name__=='__main__':run([int(j)for j in sys.argv[1:]])

