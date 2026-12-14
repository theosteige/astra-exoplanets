"""Timing and sparse, independent photometric test from IRSA ZTF."""
from ext_archives import *
from astropy.time import Time
from astropy.coordinates import EarthLocation,SkyCoord
from astropy.utils import iers
from astropy import units as u
iers.conf.auto_download=False
def robust(a):return np.median(abs(a-np.median(a)))*1.4826022185
def timing(d):
    site=EarthLocation.from_geodetic(-116.85978*u.deg,33.3563*u.deg,1706*u.m)
    # The recorded MJD is the exposure start. Check against the independently
    # reported heliocentric time from the catalogue before converting to BJD.
    pos=SkyCoord(RA*u.deg,DEC*u.deg)
    dt=d.exptime.to_numpy()/86400.
    tm=Time(d.mjd.to_numpy()+.5*dt,format='mjd',scale='utc',location=site)
    check=(tm.utc.jd+tm.light_travel_time(pos,'heliocentric').to_value(u.day)-d.hjd.to_numpy())*86400.
    print('HJD residual seconds',np.quantile(check,[0,.01,.5,.99,1]),flush=True)
    print(pd.DataFrame({'exp':d.exptime,'res':check}).groupby('exp').res.median(),flush=True)
    assert np.quantile(abs(check),.99)<2.0
    d=d.copy()
    d['hjd_difference_s']=check
    d['btjd']=tm.tdb.jd+tm.light_travel_time(pos,'barycentric').to_value(u.day)-2457000.
    yrs=tm.jyear-2017.5
    d['separation_arcsec']=np.hypot((d.ra-RA)*np.cos(np.deg2rad(DEC))*3600+yrs*.041367162,(d.dec-DEC)*3600-yrs*.001371399)
    return d
def compact(d):
    keep=(d.catflags==0)&(d.separation_arcsec<=2.)&(d.magerr>0)&np.isfinite(d.mag+d.magerr)
    d=d[keep].sort_values('btjd').drop_duplicates('expid').copy()
    x=10**(-.4*(d.mag-d.groupby('oid').mag.transform('median')))
    d['ppm']=1.e6*(x-1.)
    d['err']=1.e6*np.log(10)*.4*x*d.magerr
    d['floor']=d.groupby('oid').ppm.transform(robust)
    d['sigma']=np.maximum(d['err'],d['floor'])
    d=d[d.groupby('oid').oid.transform('size')>=10]
    return d
def trial(data,shift=0.,diagnostic=False):
    t=data.btjd.to_numpy()
    j,loss=template(t,data.exptime.to_numpy()/86400.,shift)
    y=data.ppm.to_numpy()
    group=data.group.to_numpy()
    sigma=data.sigma.to_numpy()
    w=1./sigma**2
    # Group-specific zero points, and shared scale of the predicted loss.
    def residual(a):
        a=a.copy()
        for k in np.unique(group):
            mask=(group==k)
            a[mask]-=np.average(a[mask],weights=w[mask])
        return a
    s=residual(loss);r=residual(y)
    info=(s*s)@w;value=-(s*r)@w
    if not info>1.e-5:return dict(n=0,weight=0.,score=0.)
    # One night is a cluster. Correlations are never allowed to reduce the
    # variance below independent photometric errors.
    night=np.floor(t-.2).astype(int);label,idx=np.unique(night,return_inverse=True)
    cw=np.bincount(idx,weights=abs(s)/sigma)
    sig=np.sqrt(cw@cw)
    events=np.unique(j[loss>.20*np.mean(posterior()[4])])
    vals=[]
    for e in events:
        mask=(j==e)&(loss>0.01*np.mean(posterior()[4]))
        vals.append((int(e),float(-np.dot(w[mask]*s[mask],r[mask]))))
    out=dict(n=len(events),weight=float((info/sig)**2),score=float(value/sig),value=float(value),information=float(info),
             white=float(value/np.sqrt(info)),expected=float(info/sig),scale=float(value/info),err=float(sig/info),
             positive=sum(v>0. for _,v in vals),events=vals)
    if diagnostic:
        print('In events',out,flush=True)
        points=data.copy();points['cycle']=j;points['loss_ppm']=loss;points['resid']=r;points['value']=-s*r*w
        w0=points[points.loss_ppm>.01*np.mean(posterior()[4])]
        print(w0[['btjd','cycle','loss_ppm','resid','sigma','value','group']].round(2),flush=True)
        w0.to_csv(ARCH/'ztf_windows.csv',index=False)
        if len(vals)>=2:
            worst=max(vals,key=lambda x:x[1])[0]
            out['drop']=trial(data[j!=worst],shift)['score']
    return out
def run():
    check()
    src=SRC/'irsa/ztf.csv'
    meta=json.loads(src.with_suffix('.csv.meta').read_text())
    assert meta['sha256']==file_sha(src) and meta['start']>check()['utc']
    full=timing(pd.read_csv(src))
    a=compact(full);a['group']=a['oid']
    assert len(a)>0
    z=trial(a,diagnostic=True)
    levels=[]
    for lag in np.linspace(-.50,.50,1024,endpoint=False)*np.median(posterior()[1]):
        if abs(lag)<.17:continue
        w=trial(a,lag)
        levels.append(dict(lag=lag,score=w['score'],weight=w['weight'],covered=w['n']))
    v=pd.DataFrame(levels)
    good=(v.weight>0)&v.weight.between(.4*z['weight'],2.5*z['weight'])
    rank=float((1+sum(v.score[good]>=z['score']))/(good.sum()+1))
    opposite=float((1+sum(v.score[good]<=-z['score']))/(good.sum()+1))
    out=dict(source=file_sha(src),forecast=file_sha(LOCK),initial=len(full),retained=len(a),
         matched_separation_arcsec=np.quantile(a.separation_arcsec,[0,.5,1]).tolist(),
         median_by_band=a.groupby('filtercode').mag.median().to_dict(),median_sigma_ppm=a.groupby('filtercode').sigma.median().to_dict(),
         timing_validation_s=np.quantile(full.hjd_difference_s,[.01,.5,.99]).tolist(),events=z,
         n_eligible=int(good.sum()),phase_p=rank,sign_reversed_p=opposite,
         passed=bool(z['n']>=3 and z['score']>=4. and z.get('positive',0)>=2 and z.get('drop',0.)>=2. and good.sum()>=300 and rank<=.005))
    print('Result',out,flush=True)
    v.to_csv(ARCH/'ztf_offsets.csv',index=False)
    save(ARCH/'ztf_result.json',emit(out))
if __name__=='__main__':run()
