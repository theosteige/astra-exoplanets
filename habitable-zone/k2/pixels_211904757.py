"""Read only the three K2 target pixel files behind the completed test."""
from clock_211904757 import *
from prep import get
from check_products import address
from types import SimpleNamespace
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy import units as u
import warnings
from astropy.wcs import FITSFixedWarning

OUTPUT={5:(14,2),16:(8,4),18:(14,2)}
BASE=ROOT/'camera'
# Gaia DR4 reference at J2017.5, supplied as catalog metadata by the search
# team. Proper motion in RA includes cos(dec). Parallax in mas.
STAR=(130.14671082072243,18.796492301973693,48.27844,-92.23222,12.59034)
def stellar_pos(t):
 # Barycentric position at the observation epoch. Apparent positions differ
 # by up to the parallax. No observation-specific image constraints enter.
 dt=Time(t+2454833.,format='jd',scale='tdb').jyear-2017.5
 ra,dec,pma,pmd,plx=STAR
 return np.array([ra+pma*dt/3.6e6/np.cos(np.deg2rad(dec)),dec+pmd*dt/3.6e6])
def prf(c):
 m,o=OUTPUT[c]
 f=f'kplr{m:02d}.{o}_2011265_prf.fits';p=Path('instrument')/f
 u='https://archive.stsci.edu/missions/kepler/fpc/prf/'+f
 dat=get(p,u)
 if not dat or not dat.startswith(b'SIMPLE'):raise RuntimeError(f)
 return A/p
def pixels(c):
 confirmed_test();assert c in CYCLES
 key=f'combined/{E}/tpf_{c}.fits.gz';url=address(E,c,'tpf')
 if get(key,url) is None:
  alt=url.replace('https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/')
  if get(key,alt)is None:raise RuntimeError('Pixel product unavailable')
 p=A/key
 with fits.open(p,memmap=False)as h:
  a,b,d=h[0].header,h[1].header,h[2].header
  assert a['KEPLERID']==E and a['CAMPAIGN']==c and (a['MODULE'],a['OUTPUT'])==OUTPUT[c]
  assert b['TIMESYS']=='TDB' and b['BJDREFI']==2454833
  return h[1].data.copy(),d.copy(),h[2].data.copy(),a.copy(),json.loads(p.with_suffix(p.suffix+'.json').read_bytes())
def target_pixel(h,t):
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',FITSFixedWarning)
  w=WCS(h,naxis=2)
 return np.asarray(w.all_world2pix([stellar_pos(t)],0))[0]
def fetch():
 rows=[]
 for c in CYCLES:
  d,h,ap,a,m=pixels(c)
  t=np.nanmedian(d['TIME']);sky=stellar_pos(t);px=target_pixel(h,t)
  key=dict(campaign=c,module=a['MODULE'],output=a['OUTPUT'],channel=a['CHANNEL'])
  row=dict(**key,mid=t,ra_deg=sky[0],dec_deg=sky[1],xpix=px[0],ypix=px[1],origin_x=h['CRPIX1']-1.,origin_y=h['CRPIX2']-1.,url=m['url'],sha256=m['sha256'],size=m['size'])
  rows.append(row)
  print(c,d['FLUX'].shape,np.count_nonzero(ap),key,'WCS x,y',px,'ref',row['origin_x'],row['origin_y'],flush=True)
 save(BASE/'pixel_sources.csv',rows)
 for c in CYCLES:print(prf(c),flush=True)
if __name__=='__main__':fetch()
