"""C5 pixel access with a closed two-star archive allocation."""
from fill_pixels_plan import (Path,PLAN,BASE,OUT,DATA,REG,SEAL,CATCH,TARGET,CTRL,PAIRS,T0,DUR,DEPTH,
    np,pd,read,save,emit,pin,sha,io,json,sys,re,stamp,session,sample,D,A,prf_url,tpf_urls)
from functools import lru_cache
from types import SimpleNamespace
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from coherent_data import offline
import gzip,subprocess,shutil,datetime
AUTH=OUT/'authorized.json'
ACTIVE=None


@lru_cache()
def roster():
    x=read(PLAN/'sample.csv')
    assert len(x)==2 and set(x.epic)==set(PAIRS)
    for r in x.itertuples():
        assert (r.channel,r.module,r.output)==PAIRS[r.epic]
        assert r.campaign==5 and r.test==18 and r.exposure=='spent'and r.other_uses=='forbidden'
        assert (r.url,r.mirror)==tpf_urls(r.epic)and r.prf==prf_url(r.epic)and r.guard_lower>210.
        assert set(read(BASE/'k2.csv').loc[lambda x:x.epic.eq(r.epic),'campaign'])=={5}
        assert sample()[int(r.epic)].train==(5,)and sample()[int(r.epic)].test==(18,)
    k=read(PLAN/'controls.csv')
    assert set(k.epic)=={CTRL}and sorted(k.source)==['K2-117 b','K2-117 c']
    return {r.epic:r for r in x.itertuples()},k


def check(digest):
    if not __debug__:raise RuntimeError('Python assertion support required')
    assert sha(REG.read_bytes())==digest==json.loads(SEAL.read_bytes())['registration_sha256']
    q=json.loads(REG.read_bytes())
    assert q['scope']==CATCH
    for name,h in q['inputs'].items():
        if sha(Path(name).read_bytes())!=h:raise RuntimeError('changed '+name)
    roster()
    print('Checked C5 pixel allocation',digest,len(q['inputs']),flush=True)


def authorize(digest,online=False):
    global ACTIVE
    check(digest)
    m=json.loads(AUTH.read_bytes())
    assert m['registration']==digest and m['scope']==CATCH and m['clearance']=='discovery'
    assert re.fullmatch('[0-9a-f]{40}',m['private_remote'])
    t=[datetime.datetime.fromisoformat(m[k].replace('Z','+00:00'))for k in ('verified_utc','released_utc')]
    assert t[0]<=t[1]<=datetime.datetime.now(datetime.timezone.utc)
    ACTIVE='online'if online else'offline'
    if not online:sys.addaudithook(offline)


def files(e,kind):
    assert e in PAIRS and kind in ('campaign','calibration')
    row=roster()[0][e]
    urls=(row.url,row.mirror)if kind=='campaign'else(row.prf,)
    path=DATA/Path(urls[0]).name
    tag=e+'_'+kind+'.json'
    return urls,path,OUT/'receipts'/tag,json.loads((PLAN/tag).read_bytes())


def obtain(e,kind):
    if ACTIVE not in ('online','offline'):raise RuntimeError('closed')
    urls,p,receipt,meta=files(e,kind)
    assert meta['url']==urls[0]and meta['status']==200
    expected=int(meta['bytes'])
    assert 1.e6<expected<9.e6
    if p.exists():
        raw=p.read_bytes()
        assert receipt.exists()
    else:
        if ACTIVE!='online':raise FileNotFoundError(p)
        used=int(subprocess.check_output(['du','-sk','.'],text=True).split()[0])*1024
        if used+expected>2197*2**20 or shutil.disk_usage('.').free-expected<12.15*2**30:
            raise RuntimeError('C5 pixel storage floor')
        history=[];raw=None
        for url in urls*2:
            state=dict(url=url,began=stamp())
            try:
                with session().get(url,timeout=(15,145),allow_redirects=False)as response:
                    state.update(status=response.status_code,size=len(response.content),ended=stamp())
                    if response.status_code!=200 or len(response.content)!=expected:raise IOError('mismatch')
                    raw=response.content
                history.append(state);break
            except Exception as ex:
                state.update(ended=stamp(),error=type(ex).__name__)
                history.append(state)
        log=OUT/'network'/receipt.name
        if log.exists():
            log=DATA/'replay'/(receipt.stem+'_'+str(len(list((DATA/'replay').glob(receipt.stem+'_*.json'))))+'.json')
        save(log,history)
        if raw is None:raise RuntimeError('No registered archive response')
    assert len(raw)==expected
    if receipt.exists():
        old=json.loads(receipt.read_bytes())
        assert old['url']in urls and old['sha256']==sha(raw) and old['bytes']==expected
    data=raw if kind=='calibration'else gzip.decompress(raw)
    assert data.startswith(b'SIMPLE  =')and len(data)%2880==0
    with fits.open(io.BytesIO(data),memmap=False)as hd:
        if kind=='campaign':
            h=hd[0].header
            assert h['CAMPAIGN']==5 and str(h['KEPLERID'])==e
            assert (h['CHANNEL'],h['MODULE'],h['OUTPUT'])==PAIRS[e]
            assert hd[1].header['TIMESYS']=='TDB'and hd[1].header['BJDREFI']==2454833
            assert hd[1].data['FLUX'].shape[1:]==hd[2].data.shape
            assert 3400<len(hd[1].data)<4000 and np.all(np.diff(hd[1].data['CADENCENO'])>0)
            h2=hd[2].header
            w=WCS(h2,naxis=2)
            r=roster()[0][e]
            pos=np.array(w.world_to_pixel_values(r.ra_k2,r.dec_k2))
            y,x=np.where(hd[2].data>0)
            dist=np.hypot(x-pos[0],y-pos[1])
            assert min(dist)<1.2 and (max(dist)+1.)*4.3<105.
            summary=dict(n=len(hd[1].data),pixels=len(x),max_radius=float(max(dist)),x=pos[0],y=pos[1])
        else:
            assert len(hd)>=6 and len(set(u.data.shape for u in hd[1:6]))==1
            assert all(abs(u.header['CDELT1P']-.02)<1.e-6 for u in hd[1:6])
            summary=dict(samples=list(hd[1].data.shape))
    if not receipt.exists():
        save(receipt,dict(epic=e,kind=kind,url=history[-1]['url'],bytes=len(raw),sha256=sha(raw),
             completed=history[-1]['ended'],summary=summary))
    if not p.exists():pin(p,raw)
    return data


def load(e):
    assert e in PAIRS and ACTIVE
    r=roster()[0][e]
    b=obtain(e,'campaign')
    with fits.open(io.BytesIO(b),memmap=False)as h:
        z=h[1].data;hd=h[2].header
        epoch=Time(np.nanmedian(z['TIME'])+2454833.,format='jd',scale='tdb').jyear
        dec=r.dec+(epoch-r.epoch)*r.pmdec/3.6e6
        ra=r.ra+(epoch-r.epoch)*r.pmra/3.6e6/np.cos(np.deg2rad(r.dec))
        w=WCS(hd,naxis=2)
        center=np.array(w.world_to_pixel_values(ra,dec))
        mask=h[2].data
        y,x=np.indices(mask.shape)
        radius=np.hypot(x-center[0],y-center[1])
        use=(mask>0)&(radius<4.25)
        assert np.sum(use)>6
        grid=np.column_stack([x[use],y[use]]).astype(float)
        flux=z['FLUX'][:,use].astype(float);err=z['FLUX_ERR'][:,use].astype(float)
        pos=np.column_stack([z['POS_CORR1'],z['POS_CORR2']]).astype(float)
        keep=(z['QUALITY']==0)&np.isfinite(z['TIME'])&np.isfinite(flux).all(1)&np.isfinite(err).all(1)
        keep&=np.isfinite(pos).all(1)&(abs(pos)<3).all(1)
        assert keep.sum()>1400
        det=center+np.array([hd['CRVAL1P'],hd['CRVAL2P']])
        sky=w.pixel_scale_matrix*3600.
        assert 3.6<np.sqrt(abs(np.linalg.det(sky)))<4.3
        a=SimpleNamespace(epic=e,grid=grid,radius=radius[use],ref=center,det=det,sky=sky,
           inv=np.linalg.inv(sky),wcs=w,mask=(mask[use]&2)>0,pos=pos[keep],origin=np.array([ra,dec]),epoch=epoch,
           f=flux[keep],err=err[keep],t=z['TIME'][keep].astype(float),cad=z['CADENCENO'][keep].astype(int),
           reset=z['CADENCENO'][(z['QUALITY'].astype(int)&1048576)>0].astype(int))
    return a


def restore():
    for e in (CTRL,TARGET):
        for key in ('calibration','campaign'):
            raw=obtain(e,key)
            print(e,key,len(raw),flush=True)
        a=load(e)
        print(e,len(a.t),len(a.grid),a.ref,flush=True)
    names=sorted((OUT/'receipts').glob('*.json'))
    assert len(names)==4
    save(OUT/'sources.json',{str(p):sha(p.read_bytes())for p in names})


if __name__=='__main__':
    dig,stage=sys.argv[1:]
    if stage=='--check':check(dig)
    elif stage in ('--restore','--offline'):
        authorize(dig,stage=='--restore')
        restore()
    else:raise ValueError(stage)
