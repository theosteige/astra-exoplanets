"""Third-party extractions from full-frame images. Same telescope and overlapping photon data."""
from lightcurves import *
Q=Path('data/hip8152/ffi')
TIC=164767175
def fetch(job):
    source,sec=job
    tag=f's{sec:04d}'
    path=f'{source}/{tag}/0000/0001/6476/7175/'
    stem='https://archive.stsci.edu/hlsps/'+path
    p=Q/source/f'{tag}.fits'
    if source=='qlp':
        url=stem+f'hlsp_qlp_tess_ffi_{tag}-{TIC:016d}_tess_v01_llc.fits'
    else:
        from bs4 import BeautifulSoup
        page=document(stem,Q/source/f'{tag}.html')
        opts=[s.get('href','') for s in BeautifulSoup(page,'html.parser').select('a') if s.get('href','').endswith(('_llc.fits','_lc.fits'))]
        if not opts:print('No LC',stem);return
        url=stem+opts[0]
    buf=document(url,p,lambda v:v.startswith(b'SIMPLE') and len(v)%2880==0)
    with fits.open(p) as h:
        print(job,len(h[1].data),h[1].data.names[:20],h[0].header.get("TICID"),h[1].header.get('TIMESYS'),h[1].header.get('BJDREFI'),flush=True)
        assert int(h[0].header['TICID'])==TIC
        print(job,'raw checksums',[(i,fitscheck(z,buf)) for i,z in enumerate(h) if 'CHECKSUM' in z.header])
if __name__=='__main__':print(parallel(fetch,[(z,s) for z in ['qlp','tess-spoc'] for s in [3,30,97] if s!=97 or z=='qlp'],2))
