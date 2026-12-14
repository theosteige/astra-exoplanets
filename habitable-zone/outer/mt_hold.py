"""Acquire only the exact held-out SPOC, FFI and TESSCut observations."""
from mt_fetch import *
from me_tess import hdu_ok
from mx_tess import extract
from astropy.io import fits
import zipfile,warnings
TEST=MT/'test';PHOT=MT/'held';SEAL=MT/'forecast_lock.json'
def validate(code):
    if sha(SEAL.read_bytes())!=code:raise ValueError('supply an independent test digest')
    signed=json.loads(SEAL.read_bytes())
    for f,h in signed['files'].items():
        if sha(Path(f).read_bytes())!=h:raise ValueError(('changed test file',f))
    a,rows=verify(signed['allocation'])
    allowed={(r['tic'],r['sector']):r for r in rows if r['role']=='reserve'and not r['previous']}
    selected=readcsv(MT/'planned.csv')
    if len(selected)!=100 or len(set((v['tic'],v['sector'])for v in selected))!=100:raise ValueError('unexpected test count')
    for r in selected:
        original=allowed[r['tic'],r['sector']]
        if any(original[k]!=r[k]for k in original):raise ValueError('not an authorized reserve')
    return signed,selected
def sources(r):
    if r['role']!='reserve'or r['previous']:raise ValueError('exposure reuse')
    if r['method']=='2min':return urls(r)
    if r['method']=='tesscut':
        if not r['source'].startswith('https://mast.stsci.edu/tesscut/api/v0.1/astrocut?'):raise ValueError('unexpected cutout address')
    elif not r['source'].startswith('https://archive.stsci.edu/hlsps/'):raise ValueError('unexpected MAST address')
    return [r['source']]
def held(r):
    return PHOT/r['tic']/f"{int(r['sector']):03d}.npz"
def pack_obs(t,a,b,meta):
    if len(t)<20 or not np.all(np.diff(t)>0.)or np.any(~np.isfinite(t+a+b)):raise ValueError('insufficient usable coverage')
    z=io.BytesIO();np.savez_compressed(z,t=t.astype('<f8'),p=a.astype('<f4'),s=b.astype('<f4'));out=z.getvalue()
    meta.update(nzero=len(t),extracted_sha256=sha(out))
    return meta,out
def extra(r,buf):
    method=r['method'];t,s=int(r['tic']),int(r['sector'])
    if method in {'2min','qlp','spoc_ffi'}:
        q=dict(r,mode=method)
        meta,out=extract(q,buf)
        meta.update(mode=method)
        return meta,out
    if method=='tesscut':
        with zipfile.ZipFile(io.BytesIO(buf))as z:
            names=[n for n in z.namelist()if n.lower().endswith('.fits')]
            if len(names)!=1:raise ValueError('expected a single cutout')
            b=z.read(names[0])
    elif method=='tars':b=buf
    else:raise ValueError(method)
    with fits.open(io.BytesIO(b),memmap=False)as h:
        h0,h1=h[0].header,h[1].header
        ra,de=float(r['ra']),float(r['dec'])
        for k,v in [('SECTOR',s),('CAMERA',int(r['camera'])),('CCD',int(r['ccd']))]:
            if int(h0.get(k,h1.get(k,-1)))!=v:raise ValueError((k,v))
        if len(b)%2880 or not all(hdu_ok(x,b)for x in h if 'CHECKSUM'in x.header):raise ValueError('FITS checksum')
        a=h[1].data;tm=a['TIME'].astype(float)
        si=str(h1.get('TIMESYS',h0.get('TIMESYS',''))).upper();region='';bv=''
        if method=='tars':
            if int(h0['TICID'])!=t or abs(float(h0['GAIADR3'])-int(r['gaia']))>max(5.,int(r['gaia'])*1.e-14):raise ValueError('TARS identity')
            if si!='TDB' or not 1000.<np.nanmedian(tm)<5000.:raise ValueError(('unexpected TARS scale',si))
            full=tm+2457000.
            y=a['FLUX'].astype(float)
            if not .5<np.nanmedian(y)<1.5:raise ValueError('unexpected TARS normalization')
            g=np.isfinite(full+y)&(y>0.)
            field='TARS';p=y;f=y;bv='no alternate aperture'
        else:
            from astropy.time import Time
            from astropy.coordinates import get_body_barycentric
            import astropy.units as u,astropy.constants as const
            from astropy.wcs import WCS
            if si!='TDB'or int(h1['BJDREFI'])!=2457000 or abs(float(h1['TIMEPIXR'])-.5)>.0001:raise ValueError('timing basis')
            geocent=tm-a['TIMECORR'].astype(float)
            grid=np.arange(np.nanmin(geocent)-1.,np.nanmax(geocent)+1.,.1)
            pos=get_body_barycentric('earth',Time(grid+2457000.,format='jd',scale='tdb')).xyz
            aa,dd=np.radians([ra,de]);vec=np.array([np.cos(dd)*np.cos(aa),np.cos(dd)*np.sin(aa),np.sin(dd)])
            correction=vec@((pos/const.c).to_value(u.day));full=2457000.+geocent+np.interp(geocent,grid,correction)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore');cx,cy=map(float,WCS(h[2].header,naxis=2).world_to_pixel_values(ra,de))
            if max(abs(cx-3.),abs(cy-3.))>1.25:raise ValueError('WCS position')
            pixels=np.array(a['FLUX'],dtype='f4');q=np.array(a['QUALITY'])
            if pixels.ndim!=3 or pixels.shape[1:]!=(7,7):raise ValueError('cutout shape')
            yy,xx=np.indices((7,7));rho=np.hypot(xx-cx,yy-cy)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore');bg=np.nanmedian(pixels[:,rho>2.85],axis=1)
            def circular(rad):
                ap=rho<rad
                return np.sum(pixels[:,ap],axis=1)-np.sum(ap)*bg
            p=circular(1.7);f=circular(2.5)
            g=(q==0)&np.isfinite(full+p+f)&(p>0.)&(f>0.)
            field='aperture 1.7 and 2.5 pixels';region=f'{cx:.8f},{cy:.8f}'
            bv=f'geocentric plus Earth barycentric. median correction delta in seconds {np.nanmedian((full-2457000.-tm)*86400.):.5f}'
        if np.nanmin(full)<2458250. or np.nanmax(full)>2461650.:raise ValueError('BJD TDB')
        cad=1800 if s<=26 else 600 if s<=55 else 200
        if abs(np.median(np.diff(full[g]))*86400.-cad)>3.:raise ValueError(('cadence',s))
        meta=dict(tic=t,sector=s,role=r['role'],start_bjd=float(np.nanmin(full)),end_bjd=float(np.nanmax(full)),crowd=None,cadence=cad/86400.,timeref=h1.get('TIMEREF'),timesys=si,n=len(tm),archive_sha256=sha(b),nbyte=len(b),mode=method,field=field,cxcy=region,timing=bv)
        return pack_obs(full[g],p[g],f[g],meta)
def stored(r):
    p=held(r);doc=json.loads(p.with_suffix('.json').read_bytes());b=p.read_bytes()
    if sha(b)!=doc['extracted_sha256']or doc['url']not in sources(r)or doc['tic']!=int(r['tic'])or doc['sector']!=int(r['sector']):raise ValueError('reserve receipt')
    with np.load(io.BytesIO(b))as f:return doc,tuple(f[k].astype(float)for k in ('t','p','s'))
def fetch(r):
    p=held(r);start=stamp();free();failures=[]
    if p.exists():return stored(r)[0]
    for trial in range(3):
        if trial:time.sleep(3*trial)
        for url in sources(r):
            try:
                resp=connection().get(url,timeout=(12,140)if r['method']=='tesscut'else(10,60));resp.raise_for_status()
                raw=resp.content
                if raw[:6]!=b'SIMPLE'and raw[:2]!=b'PK':raise ValueError('unrecognized archive response')
            except Exception as e:failures.append(str(e)[:100]);continue
            info,arr=extra(r,raw);free()
            info.update(url=url,first=start,received=stamp(),transfer_hash=sha(raw),transfer_bytes=len(raw),cxcy=info.get('cxcy',''),timing=info.get('timing',''))
            put(p.with_suffix('.json'),(json.dumps(info,indent=1,allow_nan=False)+'\n').encode());put(p,arr)
            return info
    raise RuntimeError((p,failures))
def run(code):
    _,rows=validate(code);out=[];failed=[]
    def handle(r):
        try:return fetch(r)
        except Exception as e:return dict(tic=r['tic'],sector=r['sector'],reason=repr(e)[:230])
    with ThreadPoolExecutor(max_workers=2)as pool:
        for j,x in enumerate(pool.map(handle,rows)):
            if 'reason'in x:failed.append(x);print('unusable',x,flush=True)
            else:out.append(x)
            if (j+1)%10==0:print('acquired',j+1,len(out),stamp(),flush=True)
    dump('test/receipt.csv.gz',out);dump('test/missing.csv',failed,['tic','sector','reason'])
    print('exposures',len(out),sum(x['nzero']for x in out),'failures',len(failed),flush=True)
if __name__=='__main__':run(sys.argv[1])
