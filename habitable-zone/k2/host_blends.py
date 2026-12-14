"""Static source association and contamination warnings, independent of photometry."""
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import host_cones as cones
from host_inventory import DEST,store,pin
from host_refine import tics
from tail19_plan import DEST as SHORT,store as shortlist
from tail19_fields import collect


def position(ra,dec,pmra,pmdec,dt):
    return ra+dt*pmra.fillna(0)/(3.6e6*np.cos(np.deg2rad(dec))),dec+dt*pmdec.fillna(0)/3.6e6


def projection(ra,dec,refra,refdec):
    return ((ra-refra+180.)%360.-180.)*np.cos(np.deg2rad(refdec))*3600.,(dec-refdec)*3600.


def approach(x,y,u,v,lo,hi):
    dt=np.clip(-(x*u+y*v)/np.maximum(1.e-16,u*u+v*v),lo-2017.5,hi-2017.5)
    return np.hypot(x+dt*u,y+dt*v),2017.5+dt


def fields(short=False):
    if short:
        _,cat=collect(False)
        m=pd.read_csv(SHORT/'sample.csv',dtype={'epic':str,'tid':str,'Gaia':str})
    else:
        m=cones.roster()
        cat=pd.concat([cones.get('g4',m.iloc[i:i+cones.STEP],i,False)
                       for i in range(0,len(m),cones.STEP)],ignore_index=True)
    z=m[['epic','tid','imaged','two_min']].merge(tics()[['tid','Gaia','ra','dec','pmra','pmdec','Tmag','GAIAmag']],
                                                  on='tid',how='left',validate='one_to_one')
    z['ra_pred'],z['dec_pred']=position(z.ra,z.dec,z.pmra,z.pmdec,17.5)
    z['has_pm']=z.pmra.notna()&z.pmdec.notna()
    if short:z['train']=m.train
    assert z.epic.is_unique and set(cat.epic)<=set(z.epic)
    return z,cat


def identify(z,cat):
    q=cat.merge(z[['epic','Gaia','ra_pred','dec_pred','has_pm','GAIAmag']],on='epic',validate='many_to_one')
    dx,dy=projection(q.ra,q.dec,q.ra_pred,q.dec_pred)
    q['residual']=np.hypot(dx,dy)
    q['same_id']=q.source_id==q.Gaia
    q['g_difference']=abs(q.phot_g_mean_mag-q.GAIAmag)
    q['consistent']=q.same_id&(q.residual<=1.)
    q=q.sort_values(['epic','consistent','residual','source_id'],ascending=[True,False,True,True])
    q['alternative']=q.groupby('epic').residual.shift(-1)
    q=q.drop_duplicates('epic')
    q['matched']=q.consistent|((q.residual<.5)&(q.alternative.fillna(1.e8)>1.0)&(q.g_difference<.8))
    p=['epic','source_id','residual','same_id','alternative','matched','g_difference','parallax',
       'parallax_error','pmra','pmdec','pmra_error','pmdec_error','ra','dec','ruwe',
       'ipd_frac_multi_peak','phot_g_mean_mag','bp_rp','teff']
    h=z.merge(q[p].rename(columns={v:'ref_'+v for v in p[1:]}),on='epic',how='left')
    h['ref_matched']=h.ref_matched.eq(True)
    return h


def associate(h,cat):
    keep=['epic','tid','Tmag','imaged','two_min',*[p for p in h if p.startswith('ref_')]]
    if 'train'in h:keep.append('train')
    q=cat.merge(h[keep],on='epic',validate='many_to_one')
    q['primary']=q.source_id==q.ref_source_id
    q['missing_pm']=q.pmra.isna()|q.pmdec.isna()|q.ref_pmra.isna()|q.ref_pmdec.isna()
    x,y=projection(q.ra,q.dec,q.ref_ra,q.ref_dec)
    u,v=(q.pmra.fillna(0)-q.ref_pmra.fillna(0))/1000.,(q.pmdec.fillna(0)-q.ref_pmdec.fillna(0))/1000.
    q['sep17']=np.hypot(x,y)
    q['min_tess'],q['when_tess']=approach(x,y,u,v,2018.5,2027.)
    q['min_k2'],q['when_k2']=approach(x,y,u,v,2014.,2018.8)
    if 'train'in q:
        dt=q.train.map({2:2014.7,12:2017.03,15:2017.73})-2017.5
        q['at_train']=np.hypot(x+u*dt,y+v*dt)
    q['delta_G']=q.phot_g_mean_mag-q.ref_phot_g_mean_mag
    # Stassun et al. (2019) eq. 1. All-sky observed colors, no dereddening.
    # Deliberately withhold values well outside the fitted color interval.
    c=q.bp_rp.where(q.bp_rp.between(-.2,3.5))
    q['proxy_T']=q.phot_g_mean_mag-.00522555*c**3+.0891337*c**2-.633923*c+.0324473
    q['proxy_ppm']=1.e6/(1.+10.**(.4*(q.proxy_T-q.Tmag)))
    q['pm_delta']=1.e3*np.hypot(u,v).where(~q.missing_pm)
    q['par_delta']=abs(q.parallax-q.ref_parallax)
    q['par_z']=q.par_delta/np.sqrt(.05**2+q.parallax_error**2+q.ref_parallax_error**2)
    q['motion_z']=q.pm_delta/np.sqrt(1.5**2+q.pmra_error**2+q.pmdec_error**2+
                                                q.ref_pmra_error**2+q.ref_pmdec_error**2)
    q['consistent_motion']=(q.par_z<3.)&(q.motion_z<3.)&(q.parallax>3*q.parallax_error)
    return q


def nearest(h,q,which):
    p=['source_id',which,'delta_G','proxy_ppm','missing_pm','consistent_motion']
    w=q.sort_values([which,'source_id']).drop_duplicates('epic')
    x=w[p+['epic']].rename(columns={k:which+'_'+k if k!=which else k for k in p})
    return h.merge(x,on='epic',how='left',validate='one_to_one')


def evaluate(short):
    z,cat=fields(short);h=identify(z,cat);q=associate(h,cat)
    others=q[~q.primary]
    for name in ['min_tess','min_k2']+(['at_train']if short else []):
        h=nearest(h,others,name)
    print('hosts, Gaia rows, unverified, ID changed',len(h),len(q),(~h.ref_matched).sum(),(~h.ref_same_id.eq(True)).sum())
    for item in [21.,42.,66.]:
        x=others[others.min_tess<item]
        k='n'+str(int(item))
        for end,y in [('',x),('_bright',x[x.proxy_ppm>=500.]),('_unknown',x[x.proxy_ppm.isna()]),('_comove',x[x.consistent_motion])]:
            h[k+end]=h.epic.map(y.groupby('epic').size()).fillna(0).astype(int)
    print(h.loc[~h.ref_matched,['epic','Gaia','ref_source_id','ref_residual','ref_same_id']].head(15).to_string(index=False))
    print('nonzero 21',h.n21.gt(0).sum(),'bright',h.n21_bright.gt(0).sum(),'unknown',h.n21_unknown.gt(0).sum())
    if short:
        print(h.sort_values('at_train')[['epic','ref_matched','at_train','at_train_delta_G','min_tess','ref_ruwe']].head(10).round(3).to_string(index=False))
        shortlist('fields',h)
    else:
        u=pd.read_csv(DEST/'fields/espucd.csv',dtype={'source_id':str})
        matches=q.merge(u,on='source_id',validate='many_to_one')
        assert matches.source_id.nunique()==len(u)
        m=matches[~matches.primary]
        print('UCD',len(matches),'primary',matches.primary.sum(),'close projection',(m.min_tess<21.).sum(),
              'consistent motion',m.consistent_motion.sum(),'unverified',(~matches.ref_matched).sum())
        print(m.sort_values('min_tess')[['epic','teff_espucd','flags_espucd','min_tess','delta_G','pm_delta','par_delta','consistent_motion']].head(16).round(2).to_string(index=False))
        store('espucd_links',matches);store('neighborhood',h)
    return h,q


if __name__=='__main__':evaluate('--short'in sys.argv)
