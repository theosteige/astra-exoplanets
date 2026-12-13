"""Obtain the 20-second products overlapping sectors 105 and 106."""
from tic197_scene import *
import gzip
def fastpath(s):return DATA/f'fast{s}.npz'
def fast(s):
    p=fastpath(s)
    if not p.exists():
        v=gzip.decompress((DATA/f'tesscurl_sector_{s}_fast-lc.sh.gz').read_bytes()).decode()
        row,=[q for q in v.splitlines()if f'-{TIC:016d}-' in q]
        filename=row.split()[-1].split('/')[-1]
        assert filename.endswith('fast-lc.fits') and filename.startswith('tess')
        a,meta=readproduct((TIC,s,filename))
        np.savez_compressed(p,**a)
        meta['extracted_sha256']=sha(p.read_bytes())
        save(p.with_suffix('.json'),json.dumps(meta,indent=1).encode())
    with np.load(p) as h:d={k:h[k].astype('d')for k in h.files}
    return d
if __name__=='__main__':
    for s in [105,106]:
        d=fast(s)
        x=d['TIME']-E-P*ALL[s]
        ok=(d['QUALITY']==0)&(abs(x)<D*.5)
        print(s,round(86400*np.nanmedian(np.diff(d['TIME'])),4),ok.sum(),np.isfinite(d['PDCSAP_FLUX'][ok]).sum(),(abs(x)<D*.5).sum(),flush=True)
