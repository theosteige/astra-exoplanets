"""Independent target aperture measurements with background projection.
Use Gaia DR4 catalog coordinates, TIC estimates, and MAST detector PRFs.
"""
from focus_pixels import *
import gaia,warnings
from functools import lru_cache
import hip_prf as lib
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares
from types import SimpleNamespace
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.table import Table
from astroquery.mast import Catalogs
from astropy.utils.exceptions import AstropyWarning
from hip_auxlikelihood import fixed,basis,robust
from short_check import trapezoid
OUT=Path('results/focused');OUT.mkdir(exist_ok=True)
def gettic(t):
    fn=sub(t,0).parent/'tic.ecsv'
    if not fn.exists():
        h=header(t)
        a=Catalogs.query_region(SkyCoord(h['RA_OBJ'],h['DEC_OBJ'],unit='deg'),radius=.042*u.deg,catalog='TIC')
        a.write(fn,format='ascii.ecsv')
    return Table.read(fn,format='ascii.ecsv').to_pandas()
@lru_cache(64)
def raw(t,s,k):
    return dict(np.load(sub(t,s,k)))
@lru_cache(72)
def prfgeom(t,s,k):
    f=sub(t,s,k)
    W=Header.fromstring(f.with_suffix('.wcs').read_text(),sep='\n')
    meta=json.loads(f.with_suffix('.json').read_text())
    if k=='tp':
        row=W['CRVAL2P']+meta['yc']+1.-W['CRPIX2P']
        col=W['CRVAL1P']+meta['xc']+1.-W['CRPIX1P']
    else:
        hd=f.with_suffix('.txt').read_text()
        def origin(ax):
            m=re.search(r'(?m)^'+str(ax)+r'CRV5P\s*=\s*([\-0-9.]+)',hd)
            return float(m.group(1))
        row=origin(2)+meta['yc'];col=origin(1)+meta['xc']
    if s>=4:sam=lib.getprf(meta['camera'],meta['ccd'],row,col)
    else:
        prev,folder=lib.BASE,lib.PRF
        try:
            lib.BASE=prev.replace('start_s0004','start_s0001');lib.PRF=Path('data/focused/prf1');lib.PRF.mkdir(exist_ok=True)
            lib.index.cache_clear();sam=lib.getprf(meta['camera'],meta['ccd'],row,col)
        finally:
            lib.BASE=prev;lib.PRF=folder;lib.index.cache_clear()
    z=np.arange(-58,59)/9.
    sp=RectBivariateSpline(z,z,sam)
    def val(dx,dy):
        return np.where((abs(dx)<=6.4)&(abs(dy)<=6.4),sp.ev(np.clip(dy,-6.4,6.4),np.clip(dx,-6.4,6.4)),0.)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',AstropyWarning)
        w=WCS(W,naxis=2)
    return val,w,meta
def download(t):
    try:
        a=gettic(t)
        print('TIC',t,len(a),a.loc[a.ID.astype(str)==str(t),['ID','GAIA','Tmag','ra','dec','pmRA','pmDEC','rad','mass']].to_string(index=False),flush=True)
    except Exception as err:print('failed tic',t,repr(err)[:118])
    for p in sorted(sub(t,0).parent.glob('*_*.npz')):
        k,s=p.stem.split('_')
        try:prfgeom(t,int(s),k);print('prf',t,s,k,flush=True)
        except Exception as err:print('failed prf',t,s,k,repr(err)[:200])
if __name__=='__main__' and sys.argv[1]=='models':
    for t in [L,C]:download(t)


@lru_cache(None)
def catalog(t):
    b=gettic(t).copy()
    rawid=b.loc[b.ID.astype(str)==str(t),'GAIA'].iat[0]
    u=gaia.neighbors(t,rel=4).copy()
    u['id']=u.source_id.astype(str)
    b=b[b.GAIA.notna()].sort_values('Tmag').drop_duplicates('GAIA')
    u=u.merge(b[['ID','GAIA','Tmag']],left_on='id',right_on='GAIA',how='left')
    u['primary']=u.id==str(rawid)
    if u.primary.sum()!=1:
        h=header(t)
        dd=np.hypot((u.ra-h['RA_OBJ'])*np.cos(np.deg2rad(u.dec)),u.dec-h['DEC_OBJ'])*3600.
        assert dd.min()<6.
        u['primary']=dd==dd.min()
    u=u.sort_values(['primary','phot_g_mean_mag'],ascending=[False,True]).reset_index(drop=True)
    # Conservative magnitudes for sources lacking a valid TIC match.
    rp=u.phot_rp_mean_mag
    u['mag']=u.Tmag.fillna(rp+.08).fillna(u.phot_g_mean_mag-.7).clip(upper=25.)
    u['mag']=u.mag.fillna(23.)
    u['rate']=10.**(.4*(20.44-u.mag))
    u['r']=np.hypot((u.ra-u.ra.iat[0])*np.cos(np.deg2rad(u.dec)),u.dec-u.dec.iat[0])*3600.
    return u
@lru_cache(84)
def coords(t,s,k):
    val,w,m=prfgeom(t,s,k)
    c=catalog(t).copy()
    yr=Time(2457000.+.5*(m['start']+m['stop']),format='jd',scale='tdb').jyear
    dt=yr-c.ref_epoch
    ra=c.ra+dt*c.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(c.dec)))
    dec=c.dec+dt*c.pmdec.fillna(0.)/3.6e6
    c['x0'],c['y0']=w.world_to_pixel_values(ra.to_numpy(),dec.to_numpy())
    return c
def fitref(t,s,k,img,catalog_override=None):
    val,w,m=prfgeom(t,s,k)
    cat=(coords(t,s,k) if catalog_override is None else catalog_override).copy()
    yy,xx=np.indices(img.shape,dtype=float)
    u=xx.ravel();v=yy.ravel();z=img.ravel();good=np.isfinite(z)
    # Fit a common translation of Gaia source positions and allow modest
    # deviations from catalogued fluxes. Use the 85 strongest sources.
    cat=cat[(cat.mag<max(18.,cat.mag.iat[0]+5.))|cat.primary].sort_values(['primary','mag'],ascending=[False,True]).head(85).copy().reset_index(drop=True)
    xc=cat.x0.to_numpy();yc=cat.y0.to_numpy();r=cat.rate.to_numpy()
    def comp(dx,dy):
        return val(u[None,:]-xc[:,None]-dx,v[None,:]-yc[:,None]-dy)
    sky=np.c_[np.ones(len(z)),u-u.mean(),v-v.mean()]
    gain=np.percentile(z[good],20)
    scale=np.maximum(.009*r[0]**.5,1.)+np.sqrt(abs(z-gain))*.16+.014*abs(z-gain)
    scale=np.where(good,scale,1.e9)
    z=np.where(good,z,gain)
    def profile(q,out=False):
        p=comp(*q)
        a=np.c_[p.T*r,sky]
        prior=np.r_[np.ones(len(r)),0.,0.,0.]
        pen=np.r_[1.,np.full(len(r)-1,6.),0.,0.,0.]
        B=np.r_[a/scale[:,None],np.diag(pen)]
        y=np.r_[z/scale,prior*pen]
        coef=np.linalg.lstsq(B,y,rcond=1.e-8)[0]
        if out:return p,coef,a@coef,coef[:len(r)]*r,sky@coef[-3:]
        return np.r_[B@coef-y,np.array(q)/.22]
    fit=least_squares(profile,[0.,0.],bounds=(-1.6,1.6),loss='soft_l1',max_nfev=20)
    p,cf,model,fl,bg=profile(fit.x,True)
    cat['x']=xc+fit.x[0];cat['y']=yc+fit.x[1];cat['counts']=fl
    return SimpleNamespace(cat=cat,f=float(fl[0]),shift=fit.x,prf=p,u=u,v=v,x=u-cat.x.iat[0],y=v-cat.y.iat[0],sky=sky,
                     med=z,model=model,background=bg,star=p[0],good=good,img=img,m=m,T=w.pixel_scale_matrix*3600.,fn=val)
def locate(t,s,k,m,span,d,which=0):
    a=raw(t,s,k)
    x=a['TIME']-m
    q=a['QUALITY']
    ok=(abs(x)<span)&(abs(x)>.8*d)&((q&~(128|4096|32768|2048|16384))==0)
    if which:ok&=abs(x)<.2
    ok&=np.isfinite(a['FLUX'][:,int(round(float(a['y']))),int(round(float(a['x'])))])
    if ok.sum()<14:return
    img=np.nanmedian(a['FLUX'][ok].astype('f8'),axis=0)
    return fitref(t,s,k,img)
def report(t):
    a=catalog(t)
    v=a[a.mag<a.mag.iat[0]+6].sort_values('r')
    print(t,'G',len(a),'close',sum(v.r<42.),'target',a.id.iat[0],round(a.parallax.iat[0],3),round(a.ruwe.iat[0],3),a.phot_variable_flag.iat[0],flush=True)
    v[[i for i in 'id ID r mag ra dec ref_epoch pmra pmdec phot_g_mean_mag phot_rp_mean_mag parallax ruwe phot_variable_flag radial_velocity radial_velocity_error'.split()if i in v]].to_csv(OUT/f'{t}_neighbors.csv',index=False)
if __name__=='__main__'and sys.argv[1]=='cats':
    for i in sys.argv[2:]:report(int(i))

