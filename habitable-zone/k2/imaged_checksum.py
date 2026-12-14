"""Audit the first authorized 2-min file from each delivery endpoint without reading photometry."""
import io,sys,hashlib
import numpy as np
from astropy.io import fits
from imaged_access import authorize,urls,save,allocation,session,stamp,RESULTS,sha


def checksum(buf,hdu):
    v=hdu.fileinfo()
    def net(start,stop):
        x=int(np.frombuffer(buf[start:stop],dtype='>u4').sum(dtype='u8'))
        while x>>32:x=(x>>32)+(x&0xffffffff)
        return x
    head,data,stop=v['hdrLoc'],v['datLoc'],v['datLoc']+v['datSpan']
    assert 0<=head<data<=stop<=len(buf) and (stop-head)%2880==0
    return net(head,stop),net(data,stop)


def compare(digest):
    authorize(digest,False)
    pair=(6997053,45)
    record=allocation()[0][pair]
    samples=[]
    for url in urls(*pair,record):
        started=stamp()
        a=session().get(url,timeout=(12.,40.))
        a.raise_for_status()
        buf=a.content
        q=dict(url=url,requested=started,received=stamp(),sha256=sha(buf),size=len(buf),units=[])
        with fits.open(io.BytesIO(buf),memmap=False)as f:
            for h in f:
                total,data=checksum(buf,h)
                q['units'].append(dict(name=h.name,checksum=total,datasum=data,check=h.header.get('CHECKSUM'),expected=h.header.get('DATASUM'),
                    astropy=int(h.verify_checksum()),data_ok=int(h.verify_datasum())))
                if 'CHECKSUM'in h.header:assert total==0xffffffff
                if 'DATASUM'in h.header:assert data==int(h.header['DATASUM'])
        print('Probed',q['sha256'],q['units'],flush=True)
        samples.append(q)
    assert len(set(x['sha256']for x in samples))==1
    save(RESULTS/'checksum_audit.json',samples)


if __name__=='__main__':compare(sys.argv[1])
