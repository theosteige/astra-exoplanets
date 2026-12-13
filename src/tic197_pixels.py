"""TIC 197591675. Preserve all original timestamps, quality and flux images.
FITS headers in JSON as records. TIC 197591673 is the adjacent co-moving star.
"""
from tic197_train import *
from astropy.wcs import WCS
from astroquery.mast import Tesscut
from astropy.time import Time
import zipfile
DATA=Path('data/sparse')/str(TIC);DATA.mkdir(exist_ok=True,parents=True)
DIR=OUT/'pixels';DIR.mkdir(exist_ok=True)
NEAR=TIC-2
SKY=(326.819235,-40.567637)
def path(sec,kind='tp'):
    return DATA/f'{kind}_{sec}.npz'
def retrieve(sec,kind='tp'):
    target=TIC if kind!='other' else NEAR
    dest=path(sec,kind)
    if dest.exists():return dest
    guard()
    if kind in ['tp','other']:
        meta=json.loads(cache(target,sec).with_suffix('.json').read_text())
        name=meta['file'].replace('_lc.fits','_tp.fits')
        for url in links(target,sec,name):
            try:
                r=ses().get(url,timeout=(15,130));r.raise_for_status()
                buf=r.content
                if buf.startswith(b'SIMPLE'):break
            except requests.RequestException:continue
        else:raise ValueError(('no pixel data',target,sec))
        stamp=dict(url=url,name=name,archive_sha256=sha(buf),size=len(buf),tic=target)
    elif kind=='ffi':
        size=13;x,y=SKY
        url=Tesscut._service_api_connection.REQUEST_URL+f'astrocut?ra={x:.8f}&dec={y:.8f}&x={size}&y={size}&units=px&sector={sec}'
        r=ses().get(url,timeout=(15,210));r.raise_for_status()
        with zipfile.ZipFile(io.BytesIO(r.content)) as z:
            name,=z.namelist()
            buf=z.read(name)
        stamp=dict(url=url,name=name,archive_sha256=sha(buf),size=len(buf),zip_sha256=sha(r.content),tic=target)
    else:raise ValueError(kind)
    with fits.open(io.BytesIO(buf),memmap=False) as tpf:
        assert len(tpf)>=3 and tpf[1].data is not None and tpf[2].data is not None
        main=tpf[0].header;ext=tpf[1].header;st=tpf[2].header
        assert main['SECTOR']==sec and ext['BJDREFI']==2457000 and ext['TIMESYS']=='TDB'
        if kind!='ffi':
            assert main['TICID']==target
            assert all(fitscheck(v,buf) for v in tpf if 'CHECKSUM' in v.header)
        else:assert np.isclose(ext['TIMEPIXR'],.5)
        a=tpf[1].data
        w=WCS(st,naxis=2)
        x,y=w.world_to_pixel_values(*SKY)
        cols=['CADENCENO','TIME','TIMECORR','QUALITY','FLUX','FLUX_ERR','POS_CORR1','POS_CORR2','FLUX_BKG','FFI_FILE']
        dat={k:np.array(a[k],copy=True) for k in cols if k in a.names}
        shape=dat['FLUX'].shape
        mask=np.asarray(tpf[2].data)
        dat.update(mask=mask,xc=float(x),yc=float(y),cd=w.pixel_scale_matrix,exposure=ext['TIMEDEL'])
        assert -1.<x<shape[2] and -1.<y<shape[1],(x,y,shape)
        stamp.update(camera=main['CAMERA'],ccd=main['CCD'],sector=sec,xc=float(x),yc=float(y),
            n=len(a),exp=ext['TIMEDEL'],date=Time.now().isot,time=time.time())
        save(dest.with_suffix('.txt'),'\n'.join(v.header.tostring(sep='\n') for v in tpf).encode())
        save(dest.with_suffix('.wcs'),st.tostring(sep='\n').encode())
    store=io.BytesIO()
    np.savez_compressed(store,**dat)
    stamp['sha_npz']=sha(store.getvalue())
    save(dest.with_suffix('.json'),json.dumps(stamp,indent=1).encode())
    save(dest,store.getvalue())
    print('stored',kind,sec,shape,round(float(x),2),round(float(y),2),round(dest.stat().st_size/1.e6,2),flush=True)
    return dest
def load(sec,kind='tp'):
    f=retrieve(sec,kind)
    with np.load(f,allow_pickle=False) as h:d={k:h[k]for k in h.files}
    return d
def inspect(arg):
    k,s=arg
    d=load(s,k)
    x0=T0+PR*{**CYC,**test_cycles}[s]
    t=d['TIME']-x0
    mask=abs(t)<3.5/48.
    flag,cnt=np.unique(d['QUALITY'][mask],return_counts=True)
    print('window',s,k,len(t),mask.sum(),dict(zip(flag.tolist(),cnt.tolist())),int(np.isfinite(d['FLUX'][mask]).sum()),flush=True)
if __name__=='__main__':
    jobs=[(key,int(s))for a in sys.argv[1:]for key,secs in [a.split(':')] for s in secs.split(',')]
    print('failed',parallel(inspect,jobs,2))

