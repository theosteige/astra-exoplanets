"""Validate predicted Kepler frame footprint from archived science HDU headers."""
from kic_lock import *
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import warnings
KD=KDIR/'headers';KD.mkdir(exist_ok=True)
def geturl():
    a=pd.read_csv(PL/'forecast.csv')
    return 'https://stpubdata.s3.amazonaws.com/'+a[a.test].path.iat[0]
def one(channel):
    size=2880*((1132*1070*4+2879)//2880)
    off=5760+(channel-1)*(8640+size)
    f=KD/f'{channel:02d}.hdr'
    if f.exists():return fits.Header.fromstring(f.read_bytes())
    for span in [4,35]:
        left=max(0,off-2880*span)
        r=ses().get(geturl(),headers={'Range':f'bytes={left}-{off+2880*(4+span)-1}'},timeout=(12,55))
        assert r.status_code==206
        b=r.content;i=b.find(b'XTENSION=')
        if i<0:continue
        h=fits.Header.fromstring(b[i:])
        if h.get('CHANNEL')!=channel:continue
        v=h.tostring().encode()
        save(f,v)
        save(f.with_suffix('.json'),json.dumps(dict(url=r.url,offset=left+i,sha256=sha(v),retrieved=Time.now().isot),indent=1).encode())
        return h
    raise ValueError(channel)
def geometry(channel):
    h=one(channel)
    a=pd.read_csv('results/focused/356158613_neighbors.csv').iloc[0]
    dt=2012.087-a.ref_epoch
    ra=a.ra+dt*a.pmra/3.6e6/np.cos(np.deg2rad(a.dec));dec=a.dec+dt*a.pmdec/3.6e6
    target=SkyCoord(ra,dec,unit='deg')
    x,y=h['NAXIS1'],h['NAXIS2']
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        w=WCS(h,naxis=2)
        if not w.has_celestial:return dict(channel=channel,valid=False)
        i,j=w.world_to_pixel(target)
        px,py=np.clip(i,0,x-1),np.clip(j,0,y-1)
        nearest=target.separation(w.pixel_to_world(px,py)).deg
    return dict(channel=channel,valid=True,hdu=h['EXTNAME'],ra=ra,dec=dec,tstart=h['TSTART'],tstop=h['TSTOP'],
        x=float(i),y=float(j),nx=x,ny=y,closest=nearest,onframe=bool(0<=i<x and 0<=j<y))
if __name__=='__main__':
    pred()
    print(geturl())
    from concurrent.futures import ThreadPoolExecutor
    u=geometry(71);print(u)
    with ThreadPoolExecutor(max_workers=3)as pool:
        df=pd.DataFrame(pool.map(geometry,list(range(1,85))))
    df.to_csv(PL/'footprint.csv',index=False)
    print('usable wcs',df.valid.sum(),'have target',df.onframe.sum())
    print(df.nsmallest(4,'closest').round(4).to_string(index=False))
