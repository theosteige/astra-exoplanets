"""Prepare exact archived inputs on a separate installation. No held-out URLs."""
from pathlib import Path
import sys,gzip,json,math,time,io
from astropy.io import fits
import numpy as np
from spectators_catalog import check,assignments,R,A,sha
from acquire import session,paths,product
from nearby_catalog import pin
from everest_prefix import prefix,url
Q=R/'receipts.json.gz'

def names():
    for (e,c),v in assignments().items():
        assert v['FCOR_url']==url(e,c)
        assert v['SFF_url']=='https://archive.stsci.edu/hlsps/'+product(e,c)
        assert c in (5,6)and v['archive']in ('everest2','everest_light')
        yield e,c,v,A/v['archive']/f'{e}_{c}.npz',paths(e,c)[0]

def collect():
    v={}
    for e,c,g,a,b in names():
        for p in (a,b):
            src=p.with_suffix('.json')
            v[str(src)]=src.read_text()
    blob=(json.dumps(v,sort_keys=True,separators=(',',':'))+'\n').encode()
    assert len(v)==2*len(assignments()) and (b'/' + b'Users/')not in blob
    pin(Q,gzip.compress(blob,mtime=0))

def verify():
    items=json.loads(gzip.decompress(Q.read_bytes()))
    assert len(items)==2*len(assignments())
    for e,c,v,a,b in names():
        for k,p in [('FCOR',a),('SFF',b)]:
            data=items[str(p.with_suffix('.json'))].encode()
            assert sha(data)==v[k+'_receipt']
            q=json.loads(data)
            assert q['epic']==e and q['camp']==c and q['sha256']==v[k] and q['url']==v[k+'_url']
    return items

def download(u,cap=None):
    time.sleep(2.35)
    hs={'Accept-Encoding':'identity'}
    if cap:hs.update(Range=f'bytes=0-{cap-1}')
    with session().get(u,headers=hs,stream=True,timeout=(10,50))as r:
        r.raise_for_status()
        return r.raw.read(cap)if cap else r.content

def repack(e,c,b):
    with fits.open(io.BytesIO(b),memmap=False)as x:
        head=x[0].header
        assert int(head.get('KEPLERID',e))==e and int(head.get('CAMPAIGN',c))==c
        tab=x[1].data
        t=tab['TIME'].astype(float);f=tab['FCOR'].astype(float);q=tab['QUALITY'].astype(np.int32)
        keep=np.isfinite(t)&np.isfinite(f)&(f>0)
        u=io.BytesIO();np.savez_compressed(u,t=t[keep],f=f[keep],q=q[keep])
        return u.getvalue()

def restore(seal):
    # This optional stage is separate from the offline analysis.
    b=(R/'registration.json').read_bytes()
    assert __debug__ and sha(b)==seal
    for k,h in json.loads(b)['inputs'].items():assert sha(Path(k).read_bytes())==h
    check();receipts=verify()
    for e,c,v,a,b in names():
        if a.is_file():assert sha(a.read_bytes())==v['packed']
        else:
            f=prefix(download(v['FCOR_url'],int(v['FCOR_size'])))
            assert sha(f)==v['FCOR']
            packet=repack(e,c,f);assert sha(packet)==v['packed']
            pin(a,packet)
        if b.is_file():assert sha(gzip.decompress(b.read_bytes()))==v['SFF']
        else:
            data=download(v['SFF_url']);assert sha(data)==v['SFF']
            pin(b,gzip.compress(data,mtime=0))
        for p in (a,b):
            k=p.with_suffix('.json')
            pin(k,receipts[str(k)].encode())
if __name__=='__main__':
    if sys.argv[1:]==['--receipts']:collect();verify()
    elif len(sys.argv)==3 and sys.argv[1]=='--restore':restore(sys.argv[2])
    elif sys.argv[1:]==['--check']:verify()
    else:raise RuntimeError('Use --check or --restore SHA')
