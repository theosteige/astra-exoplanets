"""Position-dependent TESS PRFs for the HIP 8152 detector locations.
MAST supersampled 13 x 13 pixel models at nine nodes per detector pixel.
"""
from hip_localize import *
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares
from bs4 import BeautifulSoup
import re,itertools
PRF=IN/'prf'
BASE='https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/'
@lru_cache(None)
def index(cam,ccd):
    prefix=f'cam{cam}_ccd{ccd}/'
    z=document(BASE+prefix,PRF/(prefix[:-1]+'.html'))
    d={}
    for link in BeautifulSoup(z,'html.parser').select('a[href]'):
        p=link['href']
        m=re.fullmatch(r'tess[0-9]+-prf-([0-9])-([0-9])-row([0-9]+)-col([0-9]+).fits',p)
        if not m:continue
        a,b,r,c=map(int,m.groups());assert (cam,ccd)==(a,b)
        d[(r,c)]=prefix+p
    assert len(d)==25
    return d
def bracket(A,u):
    a=np.unique(list(A));i=np.clip(np.searchsorted(a,u),1,len(a)-1)
    lo,hi=a[i-1],a[i]
    assert lo-2.<u<hi+2.
    f=np.clip((u-lo)/(hi-lo),0.,1.)
    return [(lo,1.-f),(hi,f)]
def getprf(cam,ccd,r,c):
    names=index(cam,ccd)
    rows=bracket([i for i,j in names],r)
    cols=bracket([j for i,j in names],c)
    m=np.zeros((117,117))
    for (i,wr),(j,wc) in itertools.product(rows,cols):
        rel=names[(i,j)]
        fn=PRF/Path(rel).name
        v=document(BASE+rel,fn,lambda v:v[:6]==b'SIMPLE')
        with fits.open(io.BytesIO(v)) as a:
            h=a[0].header
            assert (h['CAM'],h['CCD'],h['CCD_RREF'],h['CCD_CREF'])==(cam,ccd,i,j)
            assert h['NSAMP']==9 and abs(a[0].data.sum()-81.)<.1
            m+=wr*wc*a[0].data
    return m
@lru_cache(10)
def model(sec,cadence):
    v=header(sec)
    if cadence==120:wh=fits.getheader(TP/str(HIP)/f'{sec:03d}.fits',2)
    else:
        with np.load(fetch_windows(sec)) as a:wh=fits.Header.fromstring(str(a['header']))
    assert sec>=4
    r=wh['CRVAL2P']+wh['CRPIX2']-wh['CRPIX2P']
    c=wh['CRVAL1P']+wh['CRPIX1']-wh['CRPIX1P']
    stamp=getprf(v['CAMERA'],v['CCD'],r,c)
    vals=np.arange(-58,59)/9.
    spline=RectBivariateSpline(vals,vals,stamp)
    def evalprf(x,y):return spline.ev(y,x)
    trf=WCS(wh,naxis=2).pixel_scale_matrix*3600.
    return evalprf,wh,trf
def calibrate(pref,sec,cadence):
    prf,h,T=model(sec,cadence)
    y,x=np.indices(pref.shape)
    x=x-(h['CRPIX1']-1.);y=y-(h['CRPIX2']-1.)
    p=pref/np.nansum(pref)
    def resid(v):
        a,b,f,g=v
        return ((p-g-f*prf(x-a,y-b))/np.sqrt(np.maximum(.0004,p))).ravel()
    ans=least_squares(resid,[0.,0.,1.,.0001])
    a,b,f,g=ans.x
    ref=f*prf(x-a,y-b)
    return prf,x-a,y-b,p-g,ref,(a,b,f,g),T
def run():
    rows=[]
    for (sec,cad) in [(30,120),(97,20),(107,120),(108,120),(107,20),(108,20)]:
        stem=next(PXDIR.glob(f'p{sec}_{cad}_clean_motion_long_*.npz'))
        with np.load(stem) as z:p=z['pref']
        prf,x,y,cal,fit,param,T=calibrate(p,sec,cad)
        dx,dy,f,g=param
        resid=cal-fit
        out=dict(sec=sec,cad=cad,dx=dx,dy=dy,frac=f,bkg=g,err1=np.sum(abs(resid)),err2=np.linalg.norm(resid)/np.linalg.norm(fit),peak=np.max(cal))
        rows.append(out)
        print({k:round(float(y),4) for k,y in out.items()},flush=True)
    pd.DataFrame(rows).to_csv(PXDIR/'prf_cal.csv',index=False)
if __name__=='__main__':run()

