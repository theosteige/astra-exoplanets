"""Reconstitute the public detector calibration partition byte for byte.

Only the already registered Gaia EpochImage file is addressed. Re-fetches
never change the time recorded in the original acquisition receipt. The
audit mode streams to digests without a second copy or decoding any rows.
"""
import argparse, hashlib, json, os, shutil, tempfile
from pathlib import Path
import requests
from epic211_calibration import ACQ, OUT, read_paths

EXPECTED='33afb65d7f2084105027783f3bf2d03e62a2accd745d895423c17adc3185dd15'
def verify(path, size, md5):
    if not (path.is_file() and not path.is_symlink() and path.stat().st_size==size):
        raise ValueError(path)
    for method,expected in [('sha256',EXPECTED),('md5',md5)]:
        with path.open('rb') as f:
            if hashlib.file_digest(f,method).hexdigest()!=expected:
                raise ValueError(f'Digest mismatch for {path}')
def restore(audit=False):
    url,n,md5=read_paths()[1]
    src=json.loads((OUT/'image_acquisition.json').read_bytes())
    if (src['url'],src['bytes'],src['upstream_md5'],src['sha256'])!=(url,n,md5,EXPECTED):
        raise ValueError('Source or size changed')
    path=ACQ/url.split('/')[-1]
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists():
        verify(path,n,md5)
        if not audit:
            print('Local copy matches',EXPECTED)
            return path
    if not audit and shutil.disk_usage(path.parent).free<n+2**30:
        raise OSError('Insufficient temporary space')
    h=hashlib.sha256()
    m=hashlib.md5()
    size=0
    with tempfile.TemporaryDirectory(dir=path.parent) as td:
        part=Path(td)/path.name
        with (part.open('wb') if not audit else open(os.devnull,'wb')) as f:
            with requests.get(url,stream=True,timeout=(15,180)) as r:
                r.raise_for_status()
                if r.status_code!=200:
                    raise ValueError('Incomplete file')
                for chunk in r.iter_content(1<<20):
                    size+=len(chunk)
                    if size>n:
                        raise ValueError('Oversize file')
                    h.update(chunk)
                    m.update(chunk)
                    f.write(chunk)
        if (size,h.hexdigest(),m.hexdigest())!=(n,EXPECTED,md5):
            raise ValueError('Re-download failed validation')
        if not audit:
            verify(part,n,md5)
            os.link(part,path)
    print('Remote partition matches',size,h.hexdigest(),m.hexdigest())
    return path
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit',action='store_true',help='Stream a second copy to digest checks only')
    restore(parser.parse_args().audit)

