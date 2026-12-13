from tic425_archive import *
from httpdata import document
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
from astropy import units as u
from functools import lru_cache
import io,re
iers.conf.auto_download=False
@lru_cache(None)
def sources():
    return pd.read_csv(HOME/'field.csv').sort_values('r').reset_index(drop=True)
def proj(year):
    z=sources()
    dec=z.dec+(year-z.ref_epoch)*z.pmdec.fillna(0.)/3.6e6
    ra=z.ra+(year-z.ref_epoch)*z.pmra.fillna(0.)/3.6e6/np.cos(np.deg2rad(dec))
    return np.stack([ra,dec],1)
def getframes():
    z=pd.read_csv(A/'skymapper_siap.csv')
    p=proj(2016.)[0]
    host=SkyCoord(*p,unit='deg')
    sp=EarthLocation.from_geodetic(149.06,-31.27,1165.)
    dt=Time(z.mjd_obs.to_numpy()+.5*z.exptime.to_numpy()/86400.,format='mjd',scale='utc',location=sp)
    z['bt']=dt.tdb.jd-2457000.+dt.light_travel_time(host).to_value('day')
    z['hours']=((z.bt-2044.13866+.5*14.245168)%14.245168-.5*14.245168)*24.
    z.drop(columns=['get_fits','get_mask','get_image','preview']).to_csv(P/'times.csv',index=False)
    print(z.loc[abs(z.hours)<4.,['band','exptime','hours','bt']])
    phot=[];nerr=0
    for _,row in z[(z.exptime<100.)|(abs(z.hours)<2.)].sort_values('exptime').iterrows():
        sid=str(row.unique_image_id)
        assert re.fullmatch('[0-9-]+',sid)
        file=A/f'sm_{sid}.fits'
        assert row.get_fits.startswith('https://api.skymapper.nci.org.au/public/siap/')
        new=not file.exists()
        try:
            img=document(row.get_fits,file,lambda b:b.startswith(b'SIMPLE'))
            f=fits.open(io.BytesIO(img))
            h=f[0].header;m=f[0].data
            w=WCS(h,naxis=2);year=Time(row.mjd_obs,format='mjd').jyear
            pos=w.all_world2pix(proj(year),0)
            y,x=np.indices(m.shape);sc=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600.
            r={'band':row.band,'file':file.name,'epoch':year,'exptime':row.exptime,'bt':row.bt,'hours':row.hours,
               'scale':sc,'seeing':h.get('SEEING'),'qa':h.get('QAFWHM'),'sky':np.nanmedian(m),'sat':min(h['SATURATE'],h['SATMASK'])}
            for key,j in [('A',0),('B',int(np.argmin(abs(sources().r-62.61))))]:
                xx,yy=pos[j];dist=np.hypot(x-xx,y-yy)*sc
                r['max'+key]=np.nanmax(m[dist<2.])
                r['valid'+key]=np.isfinite(m[dist<2.]).all() and r['max'+key]<r['sat']
            phot.append(r);pd.DataFrame(phot).to_csv(P/'skymapper.csv',index=False)
            print(sid,row.band,r['validA'],r['validB'],r['qa'],round(r['maxA']),r['sat'],flush=True)
            nerr=0
        except Exception as ex:
            print('skip',sid,repr(ex)[:180],flush=True);nerr+=1
            if nerr>=3:break
        if new:time.sleep(.65)
if __name__=='__main__':getframes()
