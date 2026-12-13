"""Small local windows from original TPF and alternate visits via TESSCut."""
from lightcurves import *
from astropy.wcs import WCS
from astropy.time import Time
from astropy.io.fits import Header
import zipfile,sys
def sub(t,s,k='tp'):
    dest=Path('data/focused')/str(t)/f'{k}_{s}.npz'
    dest.parent.mkdir(exist_ok=True,parents=True)
    return dest
def header(t,s=None):
    f=cache(t,s).with_suffix('.json') if s else sorted((CURVE/str(t)).glob('*.json'))[0]
    return json.loads(f.read_text())
def retrieve(t,s,mid,span=.85,k='tp',size=13):
    dest=sub(t,s,k)
    if dest.exists():return dest
    guard()
    meta=header(t,s if k=='tp' else None)
    x,y=meta['RA_OBJ'],meta['DEC_OBJ']
    if k=='tp':
        name=meta['file'].replace('_lc.fits','_tp.fits')
        for url in links(t,s,name):
            try:
                r=ses().get(url,timeout=(15,150));r.raise_for_status()
                buf=r.content
                if buf.startswith(b'SIMPLE'):break
            except requests.RequestException:continue
        else:raise ValueError(('no pixel data',t,s))
    else:
        from astroquery.mast import Tesscut
        url=Tesscut._service_api_connection.REQUEST_URL+f'astrocut?ra={x:.8f}&dec={y:.8f}&x={size}&y={size}&units=px&sector={s}'
        r=ses().get(url,timeout=(15,260));r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content))as z:
            name,=z.namelist()
            buf=z.read(name)
    stamp=dict(tic=t,sector=s,kind=k,url=url,name=name,archive_sha256=sha(buf),size=len(buf),ra=x,dec=y)
    with fits.open(io.BytesIO(buf),memmap=False)as h:
        a=h[1].data;M=h[0].header;E=h[1].header;W=h[2].header
        assert M['SECTOR']==s and E['BJDREFI']==2457000 and E['TIMESYS']=='TDB'
        if k=='tp':
            assert M['TICID']==t
            assert all(fitscheck(v,buf)for v in h if 'CHECKSUM'in v.header)
        w=WCS(W,naxis=2)
        x,y=w.world_to_pixel_values(x,y)
        times=a['TIME'].astype(float);ok=np.ones(len(times),dtype=bool)
        if len(mid):ok=np.min(abs(times[:,None]-np.array(mid)[None,:]),axis=1)<=span
        p={k:np.array(a[k][ok],copy=True)for k in a.names if k not in ['FFI_FILE']}
        p.update(x=float(x),y=float(y),mask=np.asarray(h[2].data),cd=w.pixel_scale_matrix,exp=E['TIMEDEL'])
        stamp.update(camera=M['CAMERA'],ccd=M['CCD'],xc=float(x),yc=float(y),n=len(a),exp=E['TIMEDEL'],date=Time.now().isot,
                 start=np.nanmin(times),stop=np.nanmax(times),mid=mid,span=span,stored=sum(ok).item())
        save(dest.with_suffix('.txt'),'\n'.join(v.header.tostring(sep='\n')for v in h).encode())
        save(dest.with_suffix('.wcs'),W.tostring(sep='\n').encode())
    f=io.BytesIO();np.savez_compressed(f,**p);stamp['sha_npz']=sha(f.getvalue())
    save(dest.with_suffix('.json'),json.dumps(stamp,indent=1).encode());save(dest,f.getvalue())
    return dest
L=279401333;C=321805583
MIDS={L:{109:[4321.12,4333.389,4333.895,4335.48,4337.23],108:[4295.573,4308.347],4:[1421.423,1434.196],31:[2139.96,2149.54,2162.314]},
      C:{11:[1604.101],38:[2342.247],100:[4089.193]}}
def get(t,s,k='tp',mids=None):
    if mids is None:mids=MIDS[t][s]
    f=retrieve(t,s,mids,k=k)
    with np.load(f)as a:
        x,y=a['x'],a['y'];fl=a['FLUX'];q=a['QUALITY']
        print('OK',t,s,k,round(float(x),2),round(float(y),2),fl.shape,a.files,flush=True)
        for b in mids:
            u=abs(a['TIME']-b)<.019
            print(b,sum(u),np.unique(q[u],return_counts=True),np.isfinite(fl[u]).sum(),end=' ')
            if 'RAW_CNTS'in a and u.any():print(np.min(a['RAW_CNTS'][u]),np.max(a['RAW_CNTS'][u]))
            else:print('')
def fetch(seq):
    for args in seq:
        try:get(*args)
        except Exception as err:
            print('failed',args,repr(err)[:220],flush=True)
            traceback.print_exc(limit=2)
if __name__=='__main__':
    if sys.argv[1]=='prime':fetch([(t,s)for t in MIDS for s in MIDS[t]])
    if sys.argv[1]=='ffi':
        pp=24.60487151041333;ee=1604.100789226553
        fetch([(L,s,'ffi')for s in [109,108]]+[(C,s,'ffi',[ee+i*pp for i in range(a,b+1)])for s,a,b in [(65,59,62),(101,101,103),(102,102,104)]])

