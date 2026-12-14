"""Repeat earlier CADC lookup with a larger field for PSF comparisons."""
from epic211_archive import *
from astropy.io import fits
from astropy.wcs import WCS
from urllib.parse import urlencode
import requests
import shutil
import io
IMG=BASE/'gaia_images'
DIR=RAW/'cfht'
RESULT=IMG/'cfht'
HOST='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync?'
LOCK='f37676fe386498274ba7dfdb15893d2578bc254c2571372ad48604f6203e24ef'
def cfht(exp,radius=.083333):
    check()
    assert sha(IMG/'wide.md')==LOCK
    assert exp in (955441,955442)
    DIR.mkdir(parents=True,exist_ok=True);RESULT.mkdir(parents=True,exist_ok=True)
    tag=f'{exp}_{radius:.6f}'
    dest=DIR/(tag+'.fits')
    meta=dest.with_suffix('.json')
    url=HOST+urlencode({'ID':f'cadc:CFHT/{exp}p.fits.fz','CIRCLE':f'130.146600 18.796700 {radius:.6f}'})
    if not dest.exists():
        assert shutil.disk_usage('.').free>13.*2**30
        t=now()
        r=requests.get(url,timeout=(15,160))
        r.raise_for_status()
        assert r.content.startswith(b'SIMPLE  ='),r.content[:110]
        with fits.open(io.BytesIO(r.content),memmap=False)as f:
            print(exp,[(k.name,k.shape)for k in f],flush=True)
            assert 'ccd03'in f
        put(dest,r.content)
        put(meta,emit(dict(start=t,end=now(),url=url,plan=LOCK,sha256=sha(dest),bytes=dest.stat().st_size)))
    m=json.loads(meta.read_bytes())
    assert m['url']==url and m['plan']==LOCK and m['sha256']==sha(dest)
    return dest
def audit():
    old=json.loads((TOP/'image211/outputs/cadc_cutouts_manifest.json').read_bytes())
    for n in [955441,955442]:
        p=cfht(n)
        i=old[f'cfht_mp_i_5s_{n}']
        path=Path('image211')/i['file']
        if not path.exists():path=cfht(n,.014)
        assert sha(path)==i['sha256']
        with fits.open(p,memmap=False)as f,fits.open(path,memmap=False)as prev:
            h=f['ccd03'];h0=prev['ccd03']
            assert h.header['CCDNAME']==h0.header['CCDNAME']
            a,b=[int(round(h.header['CRPIX'+k]-h0.header['CRPIX'+k]))for k in '12']
            cut=h.data[b:b+h0.shape[0],a:a+h0.shape[1]]
            assert cut.shape==h0.shape
            print('origin and crop',n,a,b,cut.shape,np.nanmax(abs(cut-h0.data)),flush=True)
            assert np.array_equal(cut,h0.data,equal_nan=True)
            row=json.loads(p.with_suffix('.json').read_bytes())
            row.update(original=i['sha256'],origin=[a,b],shape=list(h.shape),field=h.header['OBJECT'],detector=h.header['CCDNAME'])
            put(RESULT/f'{n}.json',emit(row))
if __name__=='__main__':audit()
