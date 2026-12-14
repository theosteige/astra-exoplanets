"""Frozen ephemeris at ASAS-SN, ZTF and Gaia visit times."""
from epic211_archive import *
from epic211_rv import checked
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy import units as u
from astropy.utils import iers
iers.conf.auto_download=False
def mad(a):
    return 1.4826022185*np.median(abs(a-np.median(a)))
def ztf():
    t=pd.read_csv(checked('irsa/ztf.csv'))
    site=EarthLocation.from_geodetic(-116.85978*u.deg,33.3563*u.deg,1706*u.m)
    tm=Time(t.mjd.values+t.exptime.values/(2*86400.),format='mjd',scale='utc',location=site)
    pos=SkyCoord(RA*u.deg,DEC*u.deg)
    err=(tm.utc.jd+tm.light_travel_time(pos,'heliocentric').to_value(u.day)-t.hjd.values)*86400.
    assert np.quantile(abs(err),.99)<2.
    bt=tm.tdb.jd+tm.light_travel_time(pos,'barycentric').to_value(u.day)-2457000.
    sep=np.hypot((t.ra-RA)*np.cos(np.deg2rad(DEC))*3600-(tm.jyear-2017.5)*.048278443,
                 (t.dec-DEC)*3600+(tm.jyear-2017.5)*.092232223)
    ok=(sep<2)&(t.catflags==0)&(t.magerr>0)&np.isfinite(t.mag+t.magerr)
    x=t[ok].assign(btjd=bt[ok],sep=sep[ok],hjd_error_s=err[ok]).sort_values(['btjd','magerr']).drop_duplicates('expid')
    flux=10.**(-.4*(x.mag-15.))
    out=pd.DataFrame(dict(t=x.btjd,ex=x.exptime/86400.,flux=flux,error=flux*(np.log(10)*.4)*x.magerr,
        group=x.oid.astype(str)+'_'+x.filtercode,band=x.filtercode))
    return out,dict(raw=len(t),clean=len(out),sep_max=x.sep.max(),hjd_residual_99s=np.quantile(abs(err),.99))
def asassn():
    a=json.loads(checked('asassn/lc.json').read_bytes())
    assert a['header']['object']['star_id']==11011452 and 'BJD_TDB' in a['header']['columns'][0]['desc']
    t=pd.DataFrame(a['columns'])
    ok=(t.quality==0)&(t.flux_err>0)&np.isfinite(t.flux+t.flux_err+t.bjd)
    x=t[ok].sort_values('bjd').drop_duplicates(['camera','image_num'])
    out=pd.DataFrame(dict(t=x.bjd-2457000.,ex=90./86400.,flux=x.flux,error=x.flux_err,
        group=x.band+'_'+x.camera,band=x.band))
    return out,dict(raw=len(t),clean=len(out),exposure_assumed_s=90,includes_limits=int((x.detected==0).sum()))
def gaia():
    g=json.loads(checked('asassn/gaia_phot.json').read_bytes())
    t=pd.DataFrame(g['columns'])
    ok=np.isfinite(t.bjd_tdb_g+t.obs_time_tcb_g)
    tt=Time(t.obs_time_tcb_g[ok].values+2455197.5,format='jd',scale='tcb').tdb.jd
    error=np.max(86400*abs(t.bjd_tdb_g[ok]-tt))
    x=t[ok&(t.q_g==0)]
    out=pd.DataFrame(dict(t=x.bjd_tdb_g-2457000.,ex=44./86400.,flux=x.g_flux,error=x.g_flux_err,group='G',band='G'))
    return out,dict(raw=len(t),clean=len(out),tcb_max_residual_s=error)
def estimate(x,lag=0.,full=False):
    e,p=np.median(draws()[:2],axis=1);t=x.t.values
    dt=(t-lag-e+p/2)%p-p/2
    mask=np.flatnonzero(abs(dt)<.20)
    if not len(mask):return dict(n=0)
    j,loss=template(t[mask],x.ex.values[mask],shift=lag)
    sel=loss>1.
    if not sel.any():return dict(n=0)
    mask=mask[sel]
    idx=x.iloc[mask].copy();idx['cycle']=j[sel];idx['expected_ppm']=loss[sel];idx['phase_d']=dt[mask]
    vals=[]
    for key,ds in idx.groupby('group'):
        oth=x[(x.group==key)&(abs(dt)>.14)]
        if len(oth)<10:continue
        base=oth.flux.median()
        if base<=0:continue
        scale=1.e6/base
        f=mad(oth.flux.values)*scale
        ds=ds.copy()
        ds['loss_ppm']=(base-ds.flux)*scale
        ds['sigma_ppm']=np.hypot(np.maximum(f,ds.error*scale),f*1.2533/np.sqrt(len(oth)))
        ds['value']=ds.expected_ppm*ds.loss_ppm/ds.sigma_ppm**2
        ds['info']=(ds.expected_ppm/ds.sigma_ppm)**2
        vals.append(ds)
    if not vals:return dict(n=0)
    q=pd.concat(vals)
    by_cycle=q.groupby('cycle')[['info','value']].sum()
    v=by_cycle.value.sum();I=by_cycle['info'].sum()
    if I<=0:return dict(n=0)
    good=by_cycle[by_cycle['info']>=.005*I]
    score=dict(n=len(good),count=len(q),z=v/np.sqrt(I),expected_z=np.sqrt(I),
       scale=v/I,scale_se=1./np.sqrt(I),n_positive=int((good.value>0).sum()),max_weight=by_cycle['info'].max()/I)
    if len(good)>1:
        w=good.loc[good.value.idxmax()]
        score['drop']=(v-w.value)/np.sqrt(I-w['info'])
    if full:return score,q
    return score
def run(n=512):
    check();results={}
    for key,fn1 in [('Gaia',gaia),('ZTF',ztf),('ASASSN',asassn)]:
        x,meta=fn1()
        e,p=np.median(draws()[:2],axis=1)
        meta['nearest_days']=min(abs((x.t-e+p/2)%p-p/2))
        results[key]=meta
        print(key,meta,flush=True)
        main=estimate(x,full=True)
        if isinstance(main,dict):
            assert main['n']==0
            meta.update(covered=False)
            continue
        r,epochs=main;print('primary',r,flush=True)
        epochs.to_csv(R/(key+'_epochs.csv'),index=False)
        off=pd.DataFrame([dict(lag=lag,**estimate(x,lag))for lag in np.arange(-n//2,n//2)*(p/n)if abs(lag)>.2])
        off.to_csv(R/(key+'_offsets.csv'),index=False)
        eligible=off[(off.n>0)&off.expected_z.between(.55*r['expected_z'],1.8*r['expected_z'])]
        z=eligible.z.to_numpy()
        scale=max(1.,mad(z),np.std(z))if len(z)>1 else 1.
        meta.update(covered=True,result=r,n_eligible=len(z),scale=scale,calibrated_z=r['z']/scale,
           dimming_p=(1.+np.sum(z>=r['z']))/(1.+len(z)),brightening_p=(1.+np.sum(z<=r['z']))/(1.+len(z)))
        meta['pass']=bool(r['n']>=3 and meta['calibrated_z']>=3. and meta['dimming_p']<=.01 and r['drop']>0.)
        print(key,meta,flush=True)
    (R/'sparse.json').write_bytes(emit(dict(forecast=sha(PLAN),surveys=results)))
if __name__=='__main__':run()

