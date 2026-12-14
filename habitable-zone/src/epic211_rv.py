"""Tests of predicted orbits with Gaia DR4 and LAMOST DR12 low-resolution RVs.

Catalogue z is used as a velocity proxy. These are km/s diagnostic tests for
stellar companions. None of these data are precise enough to measure the
candidate's planetary mass.
"""
from epic211_archive import *
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.io import fits
from astropy import units as u
from astropy.utils import iers
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import chi2,norm
from itertools import combinations
iers.conf.auto_download=False
S=RAW/'extra'
C=299792.458
site=EarthLocation.from_geodetic(117.58*u.deg,40.39*u.deg,960*u.m)
pos=SkyCoord(RA*u.deg,DEC*u.deg)
def checked(rel):
    p=S/rel
    meta=json.loads(p.with_suffix(p.suffix+'.meta').read_bytes())
    assert meta['forecast']==sha(PLAN)and meta['sha256']==sha(p)
    return p
def time_choice(h):
    # Two 2022 files carry the same clock in DATE-OBS and the local DATE-BEG.
    obs=Time(h['DATE-OBS'],scale='utc',location=site)
    beg=Time(h['DATE-BEG'],scale='utc',location=site)-8.*u.hour
    end=Time(h['DATE-END'],scale='utc',location=site)-8.*u.hour
    assert 0<(end-beg).to_value(u.hour)<3.
    med=beg+(end-beg)*.5
    def residual(tm):
        return h['HELIO_RV']+pos.radial_velocity_correction('heliocentric',obstime=tm).to_value(u.km/u.s)
    def bjd(tm):
        return tm.tdb.jd+tm.light_travel_time(pos,'barycentric').to_value(u.day)
    suspect=bool(obs<beg or obs>end)
    if suspect:
        assert np.isclose((obs-beg).to_value(u.hour),8.)and abs(residual(med))<.03
        assert abs(residual(obs))>.3
    else:assert abs(residual(obs))<.03
    chosen=med if suspect else obs
    return dict(bjd_tdb=bjd(chosen),as_written=bjd(obs),dates_disagree=suspect,
        median_residual=residual(med),obs_residual=residual(obs),
        utc=chosen.isot,exposure_s=h['EXPTIME'])
def get_data():
    check()
    m=json.loads(checked('asassn/gaia.json').read_bytes())
    assert str(m['source_id'])==GID
    g=pd.DataFrame(m['rv_epochs']['columns'])
    assert len(g)==24 and not g.transit_id.duplicated().any()
    g['clean']=g.valid&(g.outlier_status.isin([0,-1]))&((g['flags']&2)==0)
    g['source']='Gaia'
    glob=pd.read_csv(checked('esa/all_source_rvs.csv')).iloc[0]
    assert str(glob.source_id)==GID
    assert np.allclose(m['summary']['rv'],[glob.radial_velocity_single,glob.radial_velocity_single_error],atol=.01)
    g['as_written']=g.bjd_tdb
    obs=[]
    for id in [627806052,714406052,980002189,995602189]:
        h=fits.getheader(checked('lamost/'+str(id)+'.fits'))
        assert h['OBSID']==id and h['HELIO'] and h['FIB_MASK']==0
        assert pos.separation(SkyCoord(h['RA_OBS']*u.deg,h['DEC_OBS']*u.deg)).arcsec<3.
        obs.append(dict(source='LAMOST',id=str(id),rv=h['Z']*C,rv_error=h['Z_ERR']*C,
                        helio=h['HELIO_RV'],snri=h['SNRI'],subclass=h['SUBCLASS'],**time_choice(h)))
    d=pd.DataFrame(obs)
    for t in [d,g]:
        for key,tw in [('sine',False),('twin',True)]:t[key]=radial(t.bjd_tdb.values-2457000.,tw).mean(axis=1)
    return d,g,glob
def solve(d,twin=False,floor=0.,written=False):
    # Report measured coefficient and unconstrained sign. In twin design either
    # star could be occulted at the zero epoch.
    t=d['as_written' if written else 'bjd_tdb'].to_numpy()-2457000.
    s=np.hypot(d.rv_error.to_numpy(),np.where(d.source=='LAMOST',floor,0.))
    y=d.rv.to_numpy();epochs=radial(t,twin)
    x=epochs.mean(1)
    inst=np.unique(d.source)
    base=(d.source.to_numpy()[:,None]==inst).astype(float)
    D=np.column_stack([base,x]);a=D/s[:,None]
    cov=np.linalg.inv(a.T@a)
    par=cov@a.T@(y/s)
    dof=len(x)-len(par)
    q=np.sum(((y-D@par)/s)**2)
    k=par[-1];se=np.sqrt(cov[-1,-1])
    error=se*np.sqrt(max(1.,q/dof))
    # K from the fixed timing distribution vs. fits with individual draws.
    e=epochs/s[:,None];v=y/s;f=base/s[:,None]
    e=e-f@np.linalg.lstsq(f,e,rcond=None)[0]
    kd=(v@e)/np.sum(e*e,axis=0)
    top=max(0.,k if not twin else abs(k))+3.*error
    def mass(m):
        return brentq(lambda c:mass_k(m,c,np.median(draws()[1])*(1+twin))*.001-top,0.,1.e9)/332946.
    return dict(n=len(x),dof=dof,period_x=1+int(twin),amplitude_kms=k,formal_se=se,inflated_se=error,
        chi2=q,p_gof=chi2.sf(q,dof),z=k/error,max_3sigma_kms=top,max_3sigma_mass_sun=mass(.323),
        timing_sd_kms=np.std(kd),phase_min=x.min(),phase_max=x.max(),**dict(zip(inst,par[:-1])))
def loo(d,tw,floor):
    return [solve(d.iloc[np.arange(len(d))!=i],tw,floor)['amplitude_kms']for i in range(len(d))]
def execute():
    d,g,a=get_data()
    summary=[]
    for p,frame in [('gaia_rv',g),('lamost_rv',d)]:
        frame.to_csv(R/(p+'.csv'),index=False)
    joint=lambda q:pd.concat([d,q],ignore_index=True)
    variants=[('Gaia clean',g[g.clean],0.,False),('Gaia valid',g[g.valid],0.,False),
              ('LAMOST formal',d,0.,False),('LAMOST +3',d,3.,False),('LAMOST +5',d,5.,False),
              ('LAMOST UTC header +3',d,3.,True),('joint clean +3',joint(g[g.clean]),3.,False),
              ('joint valid +3',joint(g[g.valid]),3.,False),('joint clean +5',joint(g[g.clean]),5.,False)]
    for label,r,floor,wr in variants:
        for tw in [False,True]:
            row=solve(r,tw,floor,wr)
            if not wr:
                q=loo(r,tw,floor)
                row.update(loo_min=min(q),loo_max=max(q))
            summary.append(dict(test=label,**row))
    q=pd.DataFrame(summary)
    print(q[['test','period_x','n','amplitude_kms','inflated_se','z','p_gof','loo_min','loo_max']].round(3).to_string(index=False))
    q.to_csv(R/'rv_fit.csv',index=False)
    print('Gaia DR4 multi-transit template T, S/N, scatter p, SB2 fraction',a.rv_template_teff,a.rv_expected_sig_to_noise,a.rv_chisq_pvalue,a.fraction_double_lined)
if __name__=='__main__':execute()
