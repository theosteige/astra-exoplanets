"""Recover fresh data from MAST, test fixed template before tuning extractions."""
from sparse_follow import *
from astroquery.mast import Tesscut
import zipfile,io,sys
from astropy.wcs import WCS
TIC=123664207
XY=89.746248,-21.575094
loc=LOC/str(TIC)
out=Path('results/toi2493')
out.mkdir(exist_ok=True,parents=True)
P,TREF,WIDTH=79.02971014,2225.822222,6.7/24
PRED=4359.6244
def cut(sec,s=13):
    p=loc/f'ffi-{sec}-{s}.zip'
    url=Tesscut._service_api_connection.REQUEST_URL+f'astrocut?ra={XY[0]}&dec={XY[1]}&x={s}&y={s}&units=px&sector={sec}'
    document(url,p,lambda buf:buf[:2]==b'PK')
    with zipfile.ZipFile(p) as z:
        assert len(z.namelist())==1
        buf=z.read(z.namelist()[0])
    h=fits.open(io.BytesIO(buf),memmap=False)
    assert h[0].header['SECTOR']==sec
    return h
if __name__=='__main__' and 'fetch' in sys.argv:
    h=cut(110)
    print(h[1].data.names,len(h[1].data),h[1].data['TIME'][[0,-1]])
    print(WCS(h[2].header).world_to_pixel_values(*XY))

def phot(sec=110,r=2,s=13):
    with cut(sec,s) as h:
        a=h[1].data
        x,y=WCS(h[2].header).world_to_pixel_values(*XY)
        jj,ii=np.indices((s,s))
        rad=np.hypot(ii-x,jj-y)
        ap=rad<=r
        t,q=a['TIME'].astype(float),a['QUALITY'].astype(int)
        flux,err=a['FLUX'].astype(float),a['FLUX_ERR'].astype(float)
        sky=np.nanmedian(flux[:,rad>4],axis=1)
        net=flux-sky[:,None,None]
        val=net[:,ap].sum(1)
        e=np.sqrt((err[:,ap]**2).sum(1))
    return t,q,val,e,sky,net,err,ap,rad
def trapezoid(t,w=WIDTH,ing=.125):
    return np.clip((.5-np.abs(t)/w)/ing,0,1)
def test(t,q,val,center=PRED,w=WIDTH,span=1):
    good=(q==0)&np.isfinite(t+val)&(abs(t-center)<span)
    u=t[good]-center
    tx=trapezoid(u,w)
    if len(u)<40 or sum(tx>0)<8:return [len(u),sum(tx>0)]+[np.nan]*5
    f=val[good]/np.median(val[good])*1e6
    m=np.stack([np.ones_like(tx),u,-tx],1)
    h=np.linalg.pinv(m)
    beta=h@f
    resid=f-m@beta
    se=resid.std(ddof=3)*np.linalg.norm(h[2])
    # 30-min block sandwich, for orientation only
    sc=np.sqrt((np.bincount(((u+span)*48).astype(int),weights=h[2]*resid)**2).sum())
    return [len(u),sum(tx>0),beta[2],se,sc,resid.std(),np.median(val[good])]
if __name__=='__main__' and 'first' in sys.argv:
    t,q,v,e,sky,*_=phot()
    print('fixed N Ntr depth_ppm white_se block_se RMS norm',*test(t,q,v))
    print('in-transit quality',np.unique(q[abs(t-PRED)<WIDTH/2],return_counts=True))
    shifts=np.arange(4346.5,4370.,.32)
    o=np.array([test(t,q,v,a) for a in shifts if abs(a-PRED)>.30])
    print('all control windows incl gaps, depth percentiles',np.nanpercentile(o[:,2],[0,16,50,84,100]))
