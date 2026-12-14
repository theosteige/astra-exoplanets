"""Look up availability of alternative FFI reductions via HTTP HEAD only."""
from mt_inventory import *
def alternates(r):
    t,s,c,h=[int(r[k])for k in ('tic','sector','camera','ccd')]
    a=dict(spoc_ffi=targets(r)['spoc_ffi'])
    if 56<=s<=96:
        a['tars']=f'https://archive.stsci.edu/hlsps/tars/sec_{s}_cam_{c}_ccd_{h}/hlsp_tars_tess_ffi_s{s:04d}-{t:016d}_tess_v01_lc.fits'
    return a
def run():
    if SL.exists():raise FileExistsError(SL)
    pending={(v['tic'],v['sector'])for v in readcsv(MT/'coverage.csv')if v['status']!='200'or 99<=int(v['sector'])<=104}
    out=[];s=requests.Session();s.headers.update({'User-Agent':'TESSAvailabilityStudy/1.0 metadata only'})
    for r in readcsv(MT/'inventory.csv'):
        if (r['tic'],r['sector'])not in pending:continue
        for name,u in alternates(r).items():
            x=dict(tic=r['tic'],sector=r['sector'],method=name,url=u,checked=stamp())
            for trial in range(2):
                try:
                    with s.head(u,allow_redirects=True,timeout=(10,20),stream=True)as h:
                        assert all(p.request.method=='HEAD'for p in h.history+[h])
                        detail=dict(status=h.status_code,nbytes=h.headers.get('Content-Length'),mime=h.headers.get('Content-Type'),etag=h.headers.get('ETag'))
                        if h.status_code in (200,404):break
                except Exception:detail=dict(status='error',nbytes='',mime='',etag='')
                time.sleep(1)
            out.append(dict(**x,**detail))
            if len(out)%10==0:print(len(out),Counter((q['method'],q['status'])for q in out),flush=True)
            if detail['status']==200:break
            time.sleep(.09)
    dump('alternates.csv',out)
    print('done',len(out),Counter((q['method'],q['status'])for q in out),flush=True)
if __name__=='__main__':run()
