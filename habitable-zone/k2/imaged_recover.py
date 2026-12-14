"""Verify original HDU bytes, including files with CHECKSUM but no DATASUM."""
from pathlib import Path
import sys,io,json,inspect
import numpy as np
from astropy.io import fits
import imaged_access as old
from imaged_checksum import checksum


def raw_check(buf,h):
    total,data=checksum(buf,h)
    if 'CHECKSUM'in h.header and total!=0xffffffff:raise ValueError('Raw HDU checksum failed')
    if 'DATASUM'in h.header and data!=int(h.header['DATASUM']):raise ValueError('Raw DATASUM failed')


def reduce_fits(buf,tic,sector):
    assert len(buf)%2880==0 and buf.startswith(b'SIMPLE')
    with fits.open(io.BytesIO(buf),memmap=False)as f:
        for h in f:
            raw_check(buf,h)
        h=f[0].header;ht=f[1].header
        assert int(h['TICID'])==tic and int(h['SECTOR'])==sector
        assert ht['BJDREFI']==2457000 and ht.get('BJDREFF',0.)==0. and ht['TIMESYS']=='TDB'
        assert abs(ht['TIMEDEL']-1./720.)<1.e-5
        a=f[1].data
        t,p,s,c=[np.array(a[k],dtype=a[k].dtype.newbyteorder('='))for k in
                 ('TIME','PDCSAP_FLUX','SAP_FLUX','CADENCENO')]
        m=(a['QUALITY']==0)&np.isfinite(t)&np.isfinite(p)&np.isfinite(s)&(p>0.)&(s>0.)
        if m.sum()<160:raise ValueError('Sparse TESS sector')
        g=(c[m].astype('int64')-int(c[0]))//4
        count=np.bincount(g);ok=count>=2
        def mean(y):return np.bincount(g,weights=y[m])[ok]/count[ok]
        b=np.column_stack((mean(t),mean(p),mean(s),count[ok]))
        assert np.min(np.diff(b[:,0]))>0.
        origin=int(np.floor(b[0,0]));b[:,0]=np.rint((b[:,0]-origin)*8640000)
        assert b[:,0].max()<2**32
        meta=dict(origin=origin,bins=len(b),camera=h['CAMERA'],ccd=h['CCD'],
                  crowd=ht.get('CROWDSAP'),flux_fraction=ht.get('FLFRCSAP'),ngood=int(m.sum()))
        return (b[:,0].astype('u4'),b[:,1].astype('f4'),b[:,2].astype('f4'),b[:,3].astype('u1')),meta


def check_code():
    before=inspect.getsource(old.reduce_fits).splitlines()
    after=inspect.getsource(reduce_fits).splitlines()
    assert len(before)==len(after)
    assert [(a.strip(),b.strip())for a,b in zip(before,after)if a!=b]==[
        ("if 'CHECKSUM'in h.header and h.verify_checksum()!=1:raise ValueError('Invalid FITS checksum')",
         'raw_check(buf,h)')]


def main(digest,addendum,root):
    index=old.PLAN/'checksum.json'
    assert old.sha(index.read_bytes())==addendum
    for name,hexsum in json.loads(index.read_bytes()).items():assert old.sha(Path(name).read_bytes())==hexsum
    old.authorize(digest,False)
    check_code()
    old.reduce_fits=reduce_fits
    old.load(root)
    first=next(q for q in json.loads(old.ledger().read_bytes())if q['key']=='6997053_45')
    assert {o['sha256']for o in json.loads((old.RESULTS/'checksum_audit.json').read_bytes())}=={first['sha256']}


if __name__=='__main__':main(sys.argv[1],sys.argv[2],Path(sys.argv[3]))
