"""Reconstruct a single offline array from a local set of previously obtained, verified public FITS.
The source directory must hold <source-product-sha256>.fits. This program never uses the network.
There is no default write. A destination must be an absent, explicitly requested new .npz file.
"""
from pathlib import Path
from verify import D,ALLOWED,selected,check_index
import argparse,io,gzip,csv,json,hashlib
import numpy as np
from astropy.io import fits
def sha(b):return hashlib.sha256(b).hexdigest()
def parse(raw,v):
    if len(raw)!=int(v['bytes'])or sha(raw)!=v['sha256']:raise ValueError('Wrong public product bytes')
    with fits.open(io.BytesIO(raw),memmap=False)as h:
        q=h[0].header;a=h[1].data
        if (q['SECTOR'],q['CAMERA'],q['CCD'])!=(int(v['sec']),int(v['cam']),int(v['ccd'])):raise ValueError('Wrong aperture')
        if len(a)!=int(v['rows']):raise ValueError('Wrong number of rows')
        if v['role']=='D':
            if int(q['GAIADR3'])!=int(v['g']):raise ValueError('Wrong Gaia ID')
            return np.rec.fromarrays([a['time'].astype('f8'),a['cal_aper_flux'].astype('f4'),a['cal_psf_flux'].astype('f4'),(a['TESS_flags']!=0).astype('u1')+2*(a['TGLC_flags']!=0).astype('u1')],names='t,a,p,f')
        if v['role']!='T'or int(q['TICID'])!=int(v['tic']):raise ValueError('Wrong role or TIC')
        return np.rec.fromarrays([a['time'].astype('f8'),a['flux'].astype('f4')],names='t,y')
def restore(g,src):
    check_index();match=[v for c in ALLOWED for v in selected(c)if v['g']==g]
    if len(match)!=1:raise ValueError('Outside the two offload classes')
    x=match[0]
    with gzip.open(D/'inputs.csv.gz','rt')as fp:visits=[v for v in csv.DictReader(fp)if v['g']==g]
    if len(visits)!=int(x['visits']):raise ValueError('Visit count')
    a={v['sec']:parse((src/(v['sha256']+'.fits')).read_bytes(),v)for v in visits}
    out=io.BytesIO();np.savez_compressed(out,**a);raw=out.getvalue()
    if sha(raw)!=x['npz_sha256']or len(raw)!=int(x['bytes']):raise ValueError('Restored array is not byte-identical. Check compression versions.')
    print('Restored in memory',g,len(raw),sha(raw))
    return raw
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('gaia');a.add_argument('source_directory',type=Path);a.add_argument('--output',type=Path)
    q=a.parse_args();data=restore(q.gaia,q.source_directory)
    if q.output is not None:
        if q.output.suffix!='.npz' or q.output.resolve().parent==(D.parent/'discovery').resolve():raise ValueError('Use a separate staging directory')
        with q.output.open('xb')as fp:fp.write(data)
