"""One 7-by-7 discovery-only TESSCut fallback for a locked gap in both QLP and SPOC."""
from ch_fetch import LOCK,RAW,roster,sha,now,check_space
import numpy as np,json
import requests,io,zipfile
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy.coordinates import get_body_barycentric
from astropy import units as u, constants as const
from astropy.utils import iers
iers.conf.auto_download=False

def cut(tic=178351350,sec=107):
 if (tic,sec)!=(178351350,107) or (tic,sec)not in roster()[3]:raise ValueError("not allocated")
 row=roster()[3][tic,sec];star=roster()[0][tic];sta=now();outdir=RAW/"cut"
 if row['role']!='discovery':raise ValueError("role")
 check_space()
 buf=outdir/str(tic)/f'{sec:03d}.npz'
 if buf.exists():return 'cached'
 buf.parent.mkdir(exist_ok=True,parents=True)
 ra,de=float(star['ra']),float(star['dec'])
 url=f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.8f}&dec={de:.8f}&x=7&y=7&units=px&sector={sec}'
 rep=requests.get(url,headers={'User-Agent':'CoolHostSurvey/1.0 (astronomy research)'},timeout=(12,130))
 rep.raise_for_status();assert rep.content[:2]==b'PK','no ZIP return'
 with zipfile.ZipFile(io.BytesIO(rep.content))as z:
  assert len(z.namelist())==1
  raw=z.read(z.namelist()[0])
 with fits.open(io.BytesIO(raw),memmap=False)as h:
  a=h[1].data;hh=h[1].header
  assert int(h[0].header['SECTOR'])==sec
  for k in ['CAMERA','CCD']:assert int(h[0].header[k])==int(row[k.lower()])
  assert hh['TIMESYS'].upper()=='TDB' and hh['BJDREFI']==2457000 and abs(hh['TIMEPIXR']-.5)<1e-4
  t=a['TIME'].astype(float);tm=t-a['TIMECORR'].astype(float)
  g=np.arange(np.nanmin(tm)-1.,np.nanmax(tm)+1.,.1)
  pos=get_body_barycentric('earth',Time(g+2457000.,format='jd',scale='tdb')).xyz
  alpha,d=np.deg2rad([ra,de]);unit=np.array([np.cos(d)*np.cos(alpha),np.cos(d)*np.sin(alpha),np.sin(d)])
  corr=unit@((pos/const.c).to_value(u.day))
  t2=tm+np.interp(tm,g,corr)
  cx,cy=map(float,WCS(h[2].header,naxis=2).world_to_pixel_values(ra,de))
  assert 1.8<cx<4.2 and 1.8<cy<4.2
  y,x=np.indices((7,7));dist=np.hypot(x-cx,y-cy)
  pixels=a['FLUX'].astype('f4');q=a['QUALITY']
  assert pixels.ndim==3 and pixels.shape[1:]==(7,7)
  good=(q==0)&np.isfinite(t2)&np.all(np.isfinite(pixels[:,dist<2.6]),axis=1)
  bg=np.nanmedian(pixels[:,dist>2.85],axis=1)
  def phot(r):
   ap=dist<r
   return np.sum(pixels[:,ap].astype('d'),axis=1)-bg*ap.sum()
  f,f2=phot(1.7),phot(2.5)
  good&=np.isfinite(f+f2)&(f>0)&(f2>0)
  assert good.sum()>50
  mem=io.BytesIO()
  np.savez(mem,t=t2[good].astype('<f8'),f=f[good].astype('<f4'),raw=f2[good].astype('<f4'))
  meta=dict(tic=tic,sector=sec,method='cutout',flux='aperture_1.7pix',raw='aperture_2.5pix',utc=sta,received=now(),url=url,sha256=sha(raw),zip_sha256=sha(rep.content),extracted_sha=sha(mem.getvalue()),bytes=len(raw),n=len(t),quality_zero=int(good.sum()),cadence=hh['TIMEDEL'],cx=cx,cy=cy,dec=de,ra=ra,t_corr_change_s=float(np.nanmedian(t2-t)*86400),freeze=LOCK)
  buf.with_suffix('.json').write_text(json.dumps(meta,indent=1))
  buf.with_suffix('.part').write_bytes(mem.getvalue());buf.with_suffix('.part').replace(buf)
 return 'ok'

if __name__=='__main__':print(cut())
