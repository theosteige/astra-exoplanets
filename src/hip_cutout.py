"""Direct reductions from SPOC full-frame detector images centered on HIP 8152.
These exposures include photons seen previously and are alternative reductions.
"""
from pixels import *
from astroquery.mast import Tesscut
from astropy.wcs import WCS
from astropy.time import Time
import zipfile
H=164767175
RAW=Path('data/hip8152/cutouts')
D=Path('results/hip8152/cutouts')
for f in (RAW,D):f.mkdir(exist_ok=True,parents=True)
T0=4275.914253
PER=40.753394
CY={3:-71,30:-53,97:-8,107:0,108:1}
CEN={s:T0+PER*n for s,n in CY.items()}
DUR=5.9747/24.
def fetch(sec,size=13):
    f=RAW/f's{sec:03d}_{size}.npz'
    if f.exists():return f
    guard()
    meta=json.loads(cache(H,sec).with_suffix('.json').read_text())
    x,y=meta['RA_OBJ'],meta['DEC_OBJ']
    url=Tesscut._service_api_connection.REQUEST_URL+f'astrocut?ra={x:.8f}&dec={y:.8f}&x={size}&y={size}&units=px&sector={sec}'
    resp=ses().get(url,timeout=(14,190))
    resp.raise_for_status();buf=resp.content
    if buf[:2]!=b'PK':raise ValueError(buf[:180])
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        assert len(z.namelist())==1
        product=z.namelist()[0]
        body=z.read(product)
    with fits.open(io.BytesIO(body)) as tpf:
        prim=tpf[0].header;a=tpf[1].data
        assert prim['SECTOR']==sec and prim['CAMERA']==meta['CAMERA'] and prim['CCD']==meta['CCD']
        h=tpf[1].header
        assert h['TIMESYS']=='TDB' and h['BJDREFI']==2457000
        assert np.isclose(h['TIMEPIXR'],.5)
        w=WCS(tpf[2].header,naxis=2)
        xc,yc=w.world_to_pixel_values(x,y)
        print('WCS position',sec,xc,yc,flush=True)
        assert min(xc,yc,size-1.-xc,size-1.-yc)>2.,(xc,yc)
        names=['TIME','TIMECORR','CADENCENO','QUALITY','FLUX','FLUX_ERR','FFI_FILE']
        dat={k:np.array(a[k],copy=True)for k in names}
        dat.update(xc=float(xc),yc=float(yc),exposure=h['TIMEDEL'],cd=w.pixel_scale_matrix)
        assert not any(d.dtype.hasobject for d in dat.values() if isinstance(d,np.ndarray))
        manifest=dict(tic=H,sec=sec,ra=x,dec=y,url=url,product=product,sha_zip=sha(buf),sha_uncompressed=sha(body),
            timestamp=Time.now().isot,frames=len(a),size_bytes=len(buf),side=size,center=[float(xc),float(yc)],exposure=h['TIMEDEL'])
        head='\n'.join(k.header.tostring(sep='\n')for k in tpf)
        save(f.with_suffix('.txt'),head.encode())
        tmp=f.with_suffix('.pending')
        with tmp.open('wb') as stream:np.savez_compressed(stream,**dat)
        manifest['sha_npz']=sha(tmp.read_bytes())
        tmp.replace(f)
        save(f.with_suffix('.json'),json.dumps(manifest,indent=1).encode())
        print('fetched',sec,len(a),manifest['exposure']*86400,f.stat().st_size,flush=True)
    return f
def load(sec,size=13):
    with np.load(fetch(sec,size)) as f:
        data={k:f[k] for k in f.files}
    return data
def times(sec,a):
    # Convert CCD-level time to target-specific BJD_TDB via the corresponding
    # two-minute SPOC barycentric correction, interpolated at exposure midpoint.
    with fits.open(TP/str(H)/f'{sec:03d}.fits',memmap=True) as f:
        tp=f[1].data
        tm=tp['TIME'].astype(float);td=tp['TIMECORR'].astype(float)
    good=np.isfinite(tm+td)
    tc=a['TIME']-a['TIMECORR'].astype(float)
    base=tm[good]-td[good]
    y=td[good]
    from scipy.interpolate import CubicSpline
    dt=CubicSpline(base,y,extrapolate=False)(tc)
    # Use linear interpolation over downlinks and clamp or extrapolate endpoints.
    idx=np.clip(np.searchsorted(base,tc),1,len(base)-1)
    bad=(np.diff(base)[idx-1]>.2)|~np.isfinite(dt)
    dt[bad]=np.interp(tc[bad],base,y)
    for edge,code in [(tc<base[0],0),(tc>base[-1],-1)]:
        dt[edge]=y[code]+(tc[edge]-base[code])*np.gradient(y,base)[code]
    return tc+dt
def inspect(sec):
    a=load(sec);q=a['QUALITY']
    t=times(sec,a)-CEN[sec]
    tr=abs(t)<DUR/2.
    flag,cnt=np.unique(q[tr],return_counts=True)
    ok=(q==0)&(abs(t)<.6)
    rng=t[ok]
    print('inspect',sec,len(t),float(a['exposure'])*86400,'in',dict(zip(flag.tolist(),cnt.tolist())),
          'range h',np.round(rng[[0,-1]]*24,3).tolist()if len(rng) else None,
          'maxmin',round(np.diff(rng).max()*1440,3)if len(rng)>1 else None,flush=True)
if __name__=='__main__':
    for s in sys.argv[1:]:
        inspect(int(s))

