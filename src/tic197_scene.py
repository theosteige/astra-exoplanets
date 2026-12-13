"""Fit a crowded neighborhood from Gaia/TIC coordinates and official TESS PRFs.
Use median out-of-transit images to calibrate a translation and source fluxes.
The close pair has an imposed aperture-free brightness ratio in these fits.
"""
from tic197_pixels import *
from tic197_alias import P,E,D,ALL,template
from astropy.table import Table
from astropy.utils.exceptions import AstropyWarning
from functools import lru_cache
from scipy.interpolate import RectBivariateSpline
from scipy.special import softmax
from scipy.linalg import pinvh
from scipy.optimize import least_squares
import warnings,re,itertools
import hip_prf as library
AID='6584427753758592640';BID='6584427758054911104'
SECS=(1,28,95,105,106)
@lru_cache(None)
def catalogue():
    tic=Table.read(DATA/'tic.ecsv',format='ascii.ecsv').to_pandas()
    g=pd.read_csv('data/gaia/dr4_197591675_125.csv.gz',dtype={'source_id':str}).copy()
    pairs=dict(zip(tic.GAIA.astype(str),tic.ID.astype(str)))
    mag=dict(zip(tic.GAIA.astype(str),tic.Tmag))
    g['id']=g.source_id.map(pairs)
    g['T']=g.source_id.map(mag)
    g=g[g['T']<18.0].sort_values('T').reset_index(drop=True).copy()
    assert g.source_id.iloc[0]==AID and g.source_id.iloc[1]==BID
    assert str(g.id.iloc[0])==str(TIC)
    g['mag_rel']=g['T']-g['T'].iloc[0]
    g['rel']=10.**(-.4*g.mag_rel)
    g['label']=[chr(65+i)for i in range(len(g))]
    return g
def getprf(era,cam,ccd,r,c):
    # Share the same checked interpolation function but keep separate index
    # directories for the Sector 1-3 and Sector 4+ detector models.
    b,prev=library.BASE,library.PRF
    try:
        library.BASE=b.replace('start_s0004',f'start_s{era:04d}')
        library.PRF=DATA/('prf_'+str(era))
        library.index.cache_clear()
        return library.getprf(cam,ccd,r,c)
    finally:
        library.BASE=b;library.PRF=prev
        library.index.cache_clear()
def tapet(sec):return 'tp' if sec in CYC else 'ffi'
@lru_cache(8)
def geom(sec,kind):
    f=path(sec,kind)
    whead=fits.Header.fromstring(f.with_suffix('.wcs').read_text(),sep='\n')
    meta=json.loads(f.with_suffix('.json').read_text())
    if kind=='tp':
        row=whead['CRVAL2P']+meta['yc']+1.-whead['CRPIX2P']
        col=whead['CRVAL1P']+meta['xc']+1.-whead['CRPIX1P']
    else:
        hd=f.with_suffix('.txt').read_text()
        def origin(ax):
            match=re.search(r'(?m)^'+str(ax)+r'CRV5P\s*=\s*([\-0-9.]+)',hd)
            return float(match.group(1))
        row=origin(2)+meta['yc'];col=origin(1)+meta['xc']
    stamp=getprf(1 if sec<4 else 4,meta['camera'],meta['ccd'],row,col)
    ticks=np.arange(-58,59)/9.
    prf=RectBivariateSpline(ticks,ticks,stamp)
    def q(dx,dy):
        return np.where((abs(dx)<=6.4)&(abs(dy)<=6.4),prf.ev(np.clip(dy,-6.4,6.4),np.clip(dx,-6.4,6.4)),0.)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',AstropyWarning)
        w=WCS(whead,naxis=2)
    m=w.pixel_scale_matrix*3600.
    catalog=catalogue().copy()
    year=Time(2457000.+E+P*ALL[sec],format='jd',scale='tdb').jyear
    dt=year-catalog.ref_epoch
    ra=catalog.ra+catalog.pmra.fillna(0.)*dt/3.6e6/np.cos(np.deg2rad(catalog.dec))
    dec=catalog.dec+catalog.pmdec.fillna(0.)*dt/3.6e6
    xc,yc=w.world_to_pixel_values(ra.to_numpy(),dec.to_numpy())
    pos=np.c_[xc,yc]
    en=(pos-pos[0])@m.T
    catalog['east']=en[:,0];catalog['north']=en[:,1];catalog['x0']=xc;catalog['y0']=yc
    return meta,q,m,catalog
def match(sec,kind,dat):
    t=dat['TIME']
    if kind=='ffi':
        other=qlp(TIC,sec)['TIME']
        other=other[np.isfinite(other)]
        idx=np.searchsorted(other,t).clip(1,len(other)-1)
        j=idx-(abs(t-other[idx-1])<abs(t-other[idx]))
        match=np.abs(other[j]-t)<.35*dat['exposure']
        t=np.where(match,other[j],t)
        assert match[(abs(t-E-ALL[sec]*P)<1.)].all()
    return t
def scene(sec,img,kind,dm=0.,bias='lin',rate='default'):
    # x0, y0 are 0-indexed subpixel coordinates.
    meta,q,T,cat=geom(sec,kind)
    pos=cat[['x0','y0']].to_numpy();rat=cat.rel.to_numpy().copy()
    rat[1]*=10.**(-.4*dm)
    u,v=np.indices(img.shape,dtype=float)[::-1]
    xp=u.ravel();yp=v.ravel();z=img.ravel()
    def comp(j,k):
        return q(xp[None]-pos[:,0:1]-j,yp[None]-pos[:,1:2]-k)
    if bias=='lin':B=np.c_[np.ones(len(z)),xp-xp.mean(),yp-yp.mean()]
    else:B=np.ones((len(z),1))
    sk=np.percentile(z,22)
    temp=comp(0.,0.)
    flux=(rat@temp)
    U=np.c_[flux,B]
    h0=np.linalg.lstsq(U,z,rcond=None)[0]
    nfree=len(pos)-2
    def pred(h):
        f=rat*h[2]
        f[2:]*=np.exp(h[3:3+nfree])
        a=comp(h[0],h[1])
        b=B@h[3+nfree:]
        return f@a+b,f,b,a
    scale=np.maximum(2.5+.028*np.abs(z-sk),.07*np.sqrt(np.maximum(0.,z)))
    if rate=='photon':scale=np.sqrt(np.maximum(65.,np.abs(z-sk)))
    if rate=='flat':scale=np.full_like(z,15.)
    def fn(h):
        model,_,_,_=pred(h)
        return np.r_[(model-z)/scale,h[3:3+nfree]/.2]
    est=np.r_[0.,0.,h0[0],np.zeros(nfree),h0[1:]]
    fit=least_squares(fn,est,x_scale='jac',loss='soft_l1',max_nfev=100)
    assert fit.success
    model,f,b,a=pred(fit.x)
    assert np.linalg.norm(fit.x[:2])<1.
    delta=z-model
    cat=cat.copy()
    cat['x']=cat.x0+fit.x[0]
    cat['y']=cat.y0+fit.x[1]
    cat['counts']=f
    core=(np.hypot(xp-pos[0,0],yp-pos[0,1])<2.25)
    r1=np.sqrt(np.mean(delta[core]**2))/np.max(z-sk)
    return SimpleNamespace(cat=cat,img=img,prf=q,translation=fit.x[:2],fm=f,prfs=a,model=model,sky=b,
           resid=delta,T=T,x=xp-cat.x.iloc[0],y=yp-cat.y.iloc[0],core_rms=r1)
@lru_cache(8)
def reference(sec,kind):
    d=load(sec,kind)
    t=match(sec,kind,d)
    x=abs(t-(E+P*ALL[sec]))
    select=(d['QUALITY']==0)&(x<.62)&(x>.10)
    assert select.sum()>40
    return np.nanmedian(d['FLUX'][select],0).astype(float)
def summarize():
    tabs=[]
    for s in SECS:
        kind=tapet(s);img=reference(s,kind)
        for dm,rate in [(0.,'default'),(-.25,'default'),(.25,'default'),(0.,'photon'),(0.,'flat')]:
            ref=scene(s,img,kind,dm,rate=rate)
            tab=ref.cat.assign(sec=s,kind=kind,dm=dm,rate=rate,dx=ref.translation[0],dy=ref.translation[1],core=ref.core_rms)
            tabs.append(tab)
            if dm==0. and rate=='default':
                a=ref.cat.iloc[1]
                print(s,kind,len(tab),'pair EN',round(a.east,2),round(a.north,2),'arcsec, shift pix',np.round(ref.translation,3),'flux',np.round(ref.fm[:3],1),'RMS%',round(100.*ref.core_rms,2),flush=True)
    p=pd.concat(tabs,ignore_index=True)
    p.to_csv(DIR/'registrations.csv',index=False)
    print(p[p.source_id==AID].groupby('sec')[['dx','dy','core']].agg(['min','max']).round(4))
if __name__=='__main__':summarize()

