"""Refit the location of the lost light on the TESS detector.

Raw cutout arrays are native TPF or FFI fluxes and errors on the selected
timestamps. X has local trend, pointing (for TPFs), overlapping earlier
signals if present, and the negative new transit template in its last column.
Per-camera calibration and proper-motion-corrected PRFs are fixed inputs.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from types import SimpleNamespace
from audit import require
import json,hashlib,io,zipfile
D=Path(__file__).resolve().parent
A=D/'inputs'
def frames():
    with np.load(A/'pixels.npz',allow_pickle=False)as data:
        for j in range(9):
            label=str(j)+'_'
            yield SimpleNamespace(**{k[len(label):]:data[k]for k in data.files if k.startswith(label)})

def verify_products(visit):
    """Compare the small bundled arrays to archive pixels in memory.

    TESSCut regenerates a FITS file on demand. A changed header does not
    matter for that product. The BTJDs and included pixels must still match.
    """
    from archive_http import archive_session
    session=archive_session()
    from astropy.io import fits
    for s,meta in json.loads((A/'pixels.json').read_text()).items():
        url=meta['url']
        require(url.startswith(('https://stpubdata.s3.amazonaws.com/tess/public/','https://mast.stsci.edu/tesscut/api/')),'unexpected archive host')
        r=session.get(url,timeout=(20,300))
        r.raise_for_status()
        buf=r.content
        if meta['kind']=='ffi':
            with zipfile.ZipFile(io.BytesIO(buf)) as z:
                item,=z.infolist()
                require(item.file_size<20_000_000,'oversize cutout')
                buf=z.read(item)
        same=hashlib.sha256(buf).hexdigest()==meta['archive_sha256']
        if meta['kind']=='tp':require(same,'TPF changed S'+s)
        with fits.open(io.BytesIO(buf),memmap=False) as h:
            require(h[0].header['SECTOR']==int(s),'wrong sector')
            a=h[1].data
            for v in visit:
                if v.sector!=int(s):continue
                idx=np.flatnonzero(np.isin(a['TIME'],v.t))
                require(np.array_equal(a['TIME'][idx],v.t),'timestamp mismatch')
                require((a['QUALITY'][idx]==0).all(),'flagged data')
                for k,vv in [('FLUX',v.raw),('FLUX_ERR',v.err)]:
                    got=a[k][idx].reshape(len(idx),-1)[:,v.sel]
                    require(np.array_equal(got,vv,equal_nan=True),'pixel mismatch S'+s+' '+k)
        print(f"S{s} verified flux, error, time, quality. Exact FITS hash {same}",flush=True)

def image(v):
    X=v.X
    H=np.linalg.pinv(X,rcond=1.e-8)
    raw=v.raw.astype(float)
    resid=raw-X@(H@raw)
    w=H[-1]*1.e6/v.ref
    y=w@raw
    errors=resid*(w/np.sqrt(np.maximum(.15,1.-(X*H.T).sum(1))))[:,None]
    var=((v.err.astype(float)*w[:,None])**2).sum(0)
    Q=np.diag(1./(var+np.median(var)*1.e-7))
    C=np.column_stack([np.ones(len(y)),v.x,v.y])
    Q-=Q@C@np.linalg.inv(C.T@Q@C)@C.T@Q
    # Normal equations for [depth, depth * east, depth * north].
    K=Q@v.B
    return SimpleNamespace(s=int(v.sector),cycle=int(v.cycle),t=v.t,G=v.B.T@K,
              f=y@K,score=errors@K,change=y,X=v.X,window=v,
              num=v.response@Q@y,den=np.diag(v.response@Q@v.response.T))

def position(vs,minutes=48.):
    inv=np.linalg.inv(sum(v.G for v in vs))
    beta=inv@sum(v.f for v in vs)
    xy=beta[1:]/beta[0]
    J=np.column_stack([-xy,np.eye(2)])/beta[0]
    # Allow correlated detector residuals within time blocks.
    # Only time differences enter. Shift the block boundaries five times.
    if minutes:
        t=np.concatenate([v.t for v in vs])
        score=np.concatenate([v.score@(J@inv).T for v in vs])
        cov=np.zeros((2,2))
        for j in range(5):
            _,loc=np.unique(np.floor(t*(1440./minutes)+(j+.5)/5),return_inverse=True)
            sums=np.zeros((loc.max()+1,2))
            np.add.at(sums,loc,score)
            cov+=sums.T@sums
        cov/=5
    else:cov=J@inv@J.T
    num=sum(v.num for v in vs)
    den=sum(v.den for v in vs)
    ll=.5*np.maximum(0.,num)**2/den
    return xy,cov,ll[0]-ll

def localize(check=False,verbose=True):
    a=list(frames())
    if check:verify_products(a)
    fits=list(map(image,a))
    z=pd.read_csv(D/'checks/location_0_err.csv')
    stars=pd.read_csv(A/'field.csv',dtype={'id':str})
    ref=pd.read_csv(D/'checks/comparisons.csv',dtype={'id':str})
    ref=ref[ref.ensembles==3]
    for name,vs in [('all',fits),('drop94',[v for v in fits if v.s!=94]),('tpf',[v for v in fits if v.s!=13])]:
        xy,cov,penalty=position(vs)
        se=np.sqrt(np.diag(cov))
        r=z[(z.use==name)&(z.minutes==48.)].iloc[0]
        require(np.allclose([*xy,*se],[r.e,r.north,r.se,r.sn],rtol=1.e-6,atol=1.e-7),'location mismatch')
        if verbose:print(f"{name}   east {xy[0]:+.3f} ± {se[0]:.3f}, north {xy[1]:+.3f} ± {se[1]:.3f} arcsec")
        if name=='all':
            for j,sid in enumerate(stars.id):
                q=ref[(ref.tag=='all')&(ref.id==sid)]
                require(len(q)==1 and abs(q.loss.iloc[0]-penalty[j])<.0001,'neighbor likelihood mismatch')
            if verbose:print("Nearby-source profile ΔlnL costs in field.csv order (diagonal weights)",np.round(penalty[1:],2))
    return fits
if __name__=='__main__':localize()
