from metadata import fetch
import json,io
from astropy.io import fits
from pathlib import Path
import numpy as np,requests
def url(tic,s,c,h):
 return f'https://archive.stsci.edu/hlsps/tars/sec_{s}_cam_{c}_ccd_{h}/hlsp_tars_tess_ffi_s{s:04d}-{tic:016d}_tess_v01_lc.fits'
if __name__=='__main__':
 g=5262666416118954368
 d=json.loads(Path(f'../ffi/train/{g}.json').read_text())
 for s in (29,):
    v=d['sectors'][str(s)]['header'];u=url(271971130,s,v['CAMERA'],v['CCD'])
    print(u,v)
    try:b=fetch('toi715_s'+str(s)+'.gz',u)
    except Exception as e:
       print(repr(e));r=requests.get(u.rsplit('/',1)[0]+'/',stream=True,timeout=(8,20));print(r.status_code,next(r.iter_content(1000)));r.close();continue
    with fits.open(io.BytesIO(b))as h:
         print(h[0].header['GAIADR3'],h[1].columns)
         y=h[1].data;print(len(b),len(y),y[:3],np.median(np.diff(y['time']))*1440.)
