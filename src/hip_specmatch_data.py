"""Access the public HIRES spectral library of Yee et al., 2016.
DOI 10.5281/zenodo.168084, CC BY 4.0. Verify size and hash before reading.
"""
import hashlib,json,time,requests,h5py
from pathlib import Path
from httpdata import guard
import os
ST=Path('data/hip8152/spectral_library')
ST.mkdir(exist_ok=True)
OUTPUT=Path('results/hip8152/spectral_library')
OUTPUT.mkdir(exist_ok=True)
H5=ST/'library.h5'
def fetch():
    if H5.exists():return H5
    z=json.load(open('ref/specmatchemp_record.json'))
    f=z['files'][0]
    assert f['key']=='library.h5' and f['size']==414217954
    url=f['links']['self']
    guard(29)
    d=hashlib.md5();sha=hashlib.sha256()
    dest=H5.with_suffix('.part')
    print(url,flush=True)
    with requests.get(url,timeout=(30,150),stream=True) as r:
        print(r.status_code,r.headers.get('Content-length'),flush=True)
        r.raise_for_status()
        with dest.open('wb') as out:
            for j,b in enumerate(r.iter_content(262144)):
                if j%128==0:
                    print('MB',round(out.tell()/1.e6),flush=True)
                    guard()
                out.write(b);d.update(b);sha.update(b)
                if out.tell()>f['size']:raise ValueError(out.tell())
    assert d.hexdigest()=='9b92d227255bf2bb0ab54784d6bcf3f2' and dest.stat().st_size==f['size']
    dest.replace(H5)
    H5.with_suffix('.json').write_text(json.dumps(dict(url=url,md5=d.hexdigest(),sha256=sha.hexdigest(),
        size=f['size'],date=time.time()),indent=2))
    return H5
if __name__=='__main__':
    with h5py.File(fetch(),'r') as h:
        def describe(k,v):
            if isinstance(v,h5py.Dataset):print(k,v.shape,str(v.dtype)[:120],flush=True)
        h.visititems(describe)

