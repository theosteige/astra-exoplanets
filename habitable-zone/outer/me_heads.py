"""Metadata-only public HLSP HTTP HEAD lookup. Any body is refused."""
from me_fetch import *
from collections import Counter
def targets(r):
    t=f"{int(r['tic']):016d}";s=f"s{int(r['sector']):04d}"
    stem='/'.join(t[i:i+4]for i in range(0,16,4))
    prefix='https://archive.stsci.edu/hlsps/'
    return dict(spoc_ffi=prefix+f'tess-spoc/{s}/target/{stem}/hlsp_tess-spoc_tess_phot_{t}-{s}_tess_v1_lc.fits',qlp=prefix+f'qlp/{s}/{stem}/hlsp_qlp_tess_ffi_{s}-{t}_tess_v01_llc.fits')
def run():
    use={r['tic']for r in getcsv('extra/nominal.csv')if r['ntce']=='0'}
    session=requests.Session();session.headers['User-Agent']='MEarthCoverageStudy/1.0'
    out=[]
    for r in getcsv('extra/inventory.csv'):
        if r['tic']not in use or r['method']!='ffi':continue
        for key,u in targets(r).items():
            b=dict(tic=r['tic'],sector=r['sector'],product=key,url=u,utc=stamp())
            try:
                with session.head(u,timeout=(10,30),allow_redirects=True,stream=True)as x:
                    assert all(v.request.method=='HEAD'for v in x.history+[x])
                    rec=dict(**b,status=x.status_code,bytes=x.headers.get('Content-Length'),mime=x.headers.get('Content-Type'),etag=x.headers.get('ETag'),modified=x.headers.get('Last-Modified'))
            except Exception as e:rec=dict(**b,status='error',bytes=0,mime='',etag='',modified='')
            out.append(rec);print(rec['tic'],rec['sector'],key,rec['status'],rec['bytes'],flush=True)
            time.sleep(.12)
    write('extra/headers.csv',out)
    print(Counter((r['product'],r['status'])for r in out))
if __name__=='__main__':run()
