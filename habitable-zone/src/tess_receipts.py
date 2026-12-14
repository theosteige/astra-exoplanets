"""Index discovery caches and restore exactly from the original FITS on demand.

The compression check includes the acquisition receipts. They retain the
original request times, even on a fresh download. Rechecks do not overwrite
a cache. New batches are stored as separate manifests.
"""
import gzip, json, io, sys, argparse
from pathlib import Path
import numpy as np
import get_lc as lc
import hybrid_ffi as hf
from cloud_products import CLOUD, ORIGIN
BASE=Path('survey/receipts')
def tables():
    s,a=lc.init()
    x,b=hf.check_inputs()
    rows={int(r.tic):r for r in x.itertuples(index=False)}
    return a,b,rows
def location(typ,tic):
    assert typ in ('ffi','spoc')
    return (hf.loc if typ=='ffi' else lc.path)(tic)
def allowed(typ,tic,m,d):
    a,b,rows=d
    if typ=='spoc':
        assert [(r['SECTOR'],r['filename'],False) for r in m]==a[tic]
        for r in m:
            assert r['TICID']==tic and r['url'] in lc.sources(tic,r['SECTOR'],r['filename'])
        return
    assert tic==m['tic'] and m['allowed']==sorted(b[tic])
    assert len({r['SECTOR']for r in m['records']})==len(m['records'])
    for r in m['records']:
        v=b[tic][r['SECTOR']]
        canonical=dict(hf.urls(rows[tic],v))[r['kind']]
        assert r['url'] in [canonical,canonical.replace(ORIGIN,CLOUD)]
def getentry(typ,tic,d):
    blob=location(typ,tic).read_bytes()
    with np.load(io.BytesIO(blob)) as h:
        m=json.loads(h['m' if typ=='ffi'else 'metadata'].tobytes())
    allowed(typ,tic,m,d)
    return dict(typ=typ,tic=tic,h=lc.digest(blob),n=len(blob),m=m)
def catalog(path):
    with gzip.open(path,'rt')as src:
        for line in src:yield json.loads(line)
def index(batch):
    name=BASE/(batch+'.jsonl.gz')
    assert not name.exists()
    d=tables()
    seen={(x['typ'],x['tic'])for a in BASE.glob('*.jsonl.gz')for x in catalog(a)}
    out=[]
    for typ,where in [('spoc',lc.HERE),('ffi',hf.FF)]:
        new=sorted(int(p.stem)for p in where.glob('*.npz') if (typ,int(p.stem))not in seen)
        print(typ,len(new),flush=True)
        for tic in new:out.append(json.dumps(getentry(typ,tic,d),separators=(',',':')))
    assert out
    lc.save(name,gzip.compress(('\n'.join(out)+'\n').encode(),compresslevel=6,mtime=0))
    print(name,len(out),lc.sha(name))
def restore(x,d,recheck):
    typ,tic,m=x['typ'],x['tic'],x['m']
    dest=location(typ,tic)
    allowed(typ,tic,m,d)
    if dest.exists():
        assert lc.sha(dest)==x['h']
        if not recheck:return
    f=io.BytesIO()
    meta=np.frombuffer(json.dumps(m).encode(),dtype='u1')
    if typ=='spoc':
        parts=[]
        for r in m:
            a,_=lc.read(tic,r['SECTOR'],r['filename'],expected=r['sha256'])
            p=lc.reduce(a)
            assert len(p)==r['nbin']
            if len(p):
                p[:,0]=np.rint((p[:,0]-r['origin'])*8640000)
                parts.append(p)
        y=np.vstack(parts)if parts else np.empty((0,4),'d')
        np.savez_compressed(f,t=y[:,0].astype('u4'),f=y[:,1].astype('f4'),s=y[:,2].astype('f4'),n=y[:,3].astype('u1'),metadata=meta)
    else:
        parts=[]
        for r in m['records']:
            url=r['url']
            alt=[url.replace(CLOUD,ORIGIN),url.replace(ORIGIN,CLOUD)]
            for u in dict.fromkeys([url]+alt):
                try:
                    res=lc.session().get(u,timeout=(12,60))
                    res.raise_for_status()
                    assert lc.digest(res.content)==r['sha256']
                    break
                except Exception as e:last=e
            else:raise last
            v=d[1][tic][r['SECTOR']]
            p,_=hf.parse(d[2][tic],v,r['kind'],res.content)
            assert len(p)==r['nbin']
            parts.append(p)
        y=np.vstack(parts)if parts else np.empty((0,4),'d')
        np.savez_compressed(f,t=y[:,0],p=y[:,1].astype('f4'),q=y[:,2].astype('f4'),exp=y[:,3].astype('u2'),m=meta)
    data=f.getvalue()
    assert lc.digest(data)==x['h']and len(data)==x['n']
    if not dest.exists()and not recheck:lc.save(dest,data)
    print(typ,tic,x['h'],len(data),flush=True)
if __name__=='__main__':
    q=argparse.ArgumentParser()
    q.add_argument('action',choices=('index','restore','recheck'))
    q.add_argument('names',nargs='+')
    z=q.parse_args()
    if z.action=='index':
        assert len(z.names)==1
        index(z.names[0])
    else:
        need=set(map(int,z.names))
        found=set()
        d=tables()
        for a in sorted(BASE.glob('*.jsonl.gz')):
            for x in catalog(a):
                if x['tic']in need:
                    found.add(x['tic'])
                    restore(x,d,z.action=='recheck')
        assert found==need,sorted(need-found)
