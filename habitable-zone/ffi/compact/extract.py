"""Retrieve only predeclared TESSCut sector pixels. No two-minute data required."""
import io,json,datetime,sys,zipfile,hashlib
from pathlib import Path
import numpy as np,requests
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import constants as const,units as u
from freeze import digest
H=Path('heldout');H.mkdir(exist_ok=True)
def sh(b):return hashlib.sha256(b).hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def fetch(g,s,d):
    assert s>55 and s not in d['train_sectors']
    meta=next(a for a in d['test'] if int(a['sector'])==s)
    dest=H/f'{g}_s{s:03d}.npz'
    rec=dest.with_suffix('.json')
    if dest.exists():
        assert digest(dest)==json.loads(rec.read_text())['extracted_sha256']
        return
    stamp=now();assert stamp>d['utc']
    url=f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={d['ra']:.8f}&dec={d['dec']:.8f}&x=9&y=9&units=px&sector={s}"
    r=requests.get(url,headers={'User-Agent':'CoolDwarfResearch/1.0 (cached TESSCut stamps)'},timeout=(15,200));r.raise_for_status()
    assert r.content[:2]==b'PK',r.content[:300]
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        assert len(z.namelist())==1
        name=z.namelist()[0];raw=z.read(name)
    with fits.open(io.BytesIO(raw),memmap=False) as f:
        p=f[0].header;h=f[1].header;a=f[1].data
        assert int(p['SECTOR'])==s and int(p['CAMERA'])==int(meta['camera']) and int(p['CCD'])==int(meta['ccd'])
        assert h['BJDREFI']==2457000 and h['TIMESYS']=='TDB' and h['TIMEPIXR']==.5
        t=a['TIME'].astype(float);corr=a['TIMECORR'].astype(float)
        tm=t-corr
        ym=2000+(np.nanmedian(t)+2457000-2451545)/365.25
        de=d['dec']+(ym-d['epoch'])*d['pmdec']/3.6e6
        ra=d['ra']+(ym-d['epoch'])*d['pmra']/3.6e6/np.cos(np.deg2rad(d['dec']))
        xx,yy=map(float,WCS(f[2].header,naxis=2).world_to_pixel_values(ra,de))
        assert 2<xx<6 and 2<yy<6,(xx,yy)
        # Geocentric barycentric correction for target; TESS displacement
        # from Earth omitted (of order one second, negligible on this grid).
        unit=np.array([np.cos(np.deg2rad(ra))*np.cos(np.deg2rad(de)),np.sin(np.deg2rad(ra))*np.cos(np.deg2rad(de)),np.sin(np.deg2rad(de))])
        grid=np.arange(np.nanmin(tm)-1,np.nanmax(tm)+1,.10)
        pos=get_body_barycentric('earth',Time(grid+2457000,format='jd',scale='tdb')).xyz
        bcorr=unit@((pos/const.c).to_value(u.day))
        tnew=tm+np.interp(tm,grid,bcorr)
        arc=dict(t=tnew,x=xx,y=yy,flux=a['FLUX'].astype('f4'),quality=a['QUALITY'].astype('i4'),dt=h['TIMEDEL'])
        doc=dict(request_utc=stamp,received_utc=now(),url=url,source_id=g,sec=s,zip_sha256=sh(r.content),fits_sha256=sh(raw),name=name,n=len(t),
                 x=xx,y=yy,exposure=h['TIMEDEL'],start=float(np.nanmin(tnew)),end=float(np.nanmax(tnew)),tcor_change_sec=float(np.nanmedian(tnew-t)*86400),
                 frozen=digest(f'predictions/{g}.json'))
        rec.with_suffix('.hdr').write_text('\n'.join(j.header.tostring(sep='\n') for j in f))
        tmp=dest.with_suffix('.tmp')
        with tmp.open('wb') as stream:np.savez_compressed(stream,**arc)
        doc['extracted_sha256']=digest(tmp)
        tmp.replace(dest);rec.write_text(json.dumps(doc,indent=1)+'\n')
        print(g,s,len(t),round(xx,3),round(yy,3),round(doc['start'],5),round(doc['end'],5),round(doc['tcor_change_sec'],2),doc['fits_sha256'],flush=True)
