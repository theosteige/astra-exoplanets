"""Download bounded Sinistro science-cutout sets. Intentionally no signed URLs on disk."""
import os,io,hashlib,time,sys,numpy as np,pandas as pd,json,requests
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS
from urllib.parse import urlparse
from epic211_lco_plan import *
FIRST='b04a801ab56acbe37fd6f0460cca57e60fa6f231c84e5587217c9b562c15c296'
def allocation(id,phase='train',proof=None):
    assert sha(SPLIT)==FIRST
    f,s=verify()
    z=f[f.id==int(id)]
    assert len(z)==1
    row=z.iloc[0]
    assert row.role==phase
    if phase=='closed':
        assert id in HOLD and proof and (D/'test_lock.json').is_file() and sha(D/'test_lock.json')==proof
        lock=json.loads((D/'test_lock.json').read_bytes())
        assert lock['assignment']==FIRST and sorted(lock['test'])==sorted(HOLD)
        for path,h in lock['inputs'].items():assert sha(TOP/path)==h
    else:assert phase in ['train','other'] and id not in HOLD and row.broad==0
    return row,s
def one(id,phase='train',proof=None):
    row,s=allocation(id,phase,proof)
    url=p.Q_LCO+str(id)+'/'
    x=requests.get(url,timeout=(10,30),allow_redirects=False)
    assert x.status_code==200,x.status_code
    z=x.json()
    fields='id basename SITEID RLEVEL OBJECT INSTRUME FILTER PROPID DATE_OBS'.split()
    assert all(str(z[t])==str(row[t])for t in fields) and z['EXPTIME']==row.EXPTIME
    assert pd.to_datetime(z['public_date'],utc=True)<pd.Timestamp(now())
    assert urlparse(z['url']).scheme=='https' and urlparse(z['url']).hostname in ['archive-lco-global.s3.us-west-2.amazonaws.com','archive-lco-global.s3.amazonaws.com']
    receipt=dict(frame=int(id),public_date=z['public_date'],basename=z['basename'],url=url,phase=phase,
        assignment=FIRST,proof=proof,start=now())
    try:
        y=requests.get(z['url'],timeout=(15,100),allow_redirects=False)
        assert y.status_code==200,y.status_code
        data=y.content
        etag=y.headers.get('ETag','').strip('"')
    except Exception as ex:raise RuntimeError(f'Image transport {id}: {type(ex).__name__}') from None
    receipt.update(end=now(),bytes=len(data),sha=hashlib.sha256(data).hexdigest(),md5=hashlib.md5(data).hexdigest(),etag=etag)
    if len(etag)==32:assert receipt['md5']==etag
    return s,receipt,fits.open(io.BytesIO(data),memmap=False,lazy_load_hdus=True)
def pilot(id):
    s,receipt,ff=one(id)
    with ff:
        print(receipt)
        for a in ff:
            h=a.header
            print(a.name,tuple(getattr(a,'shape',())),str(h.get('BITPIX')),str(h.get('EXTVER')))
            if h.get('CTYPE1'):
                print([(x,h.get(x))for x in 'DATE-OBS CCDSUM CRVAL1 CRVAL2 GAIN RDNOISE SATURATE L1FWHM AIRMASS BUNIT WCSERR'.split()])
                w=WCS(h).celestial
                r=s[s.role=='science'].iloc[0]
                print('sky only',w.all_world2pix(r.a18,r.d18,0))
    EXT.mkdir(parents=True,exist_ok=True)
    put(EXT/f'pilot_{id}.json',emit(receipt))

def digest(d):
    a=hashlib.sha256()
    for k,v in d.items():
        a.update(k.encode());a.update(np.ascontiguousarray(v).tobytes())
    return a.hexdigest()
def extract(id,phase='train',proof=None):
    s,r,ff=one(id,phase,proof)
    with ff:
        h=ff['SCI'].header
        assert h.get('WCSERR')==0 and ff['SCI'].shape==(4096,4096) and ff['BPM'].shape==ff['SCI'].shape
        assert h['GAIN']>0
        w=WCS(h).celestial
        loc=w.all_world2pix(s[['a18','d18']].values,0)
        ij=np.rint(loc).astype(int)
        z=36
        keep=np.min(np.minimum(4095-ij,ij),axis=1)>=z
        ij=ij[keep];loc=loc[keep]
        # No star catalogs or unrelated stamp pixels used.
        def boxes(ext,dtype):
            plane=ff[ext].data
            return np.stack([plane[y-z:y+z+1,x-z:x+z+1]for x,y in ij]).astype(dtype)
        d=dict(sid=s.source_id.to_numpy('<i8')[keep],xy=loc.astype('<f8'),data=boxes('SCI','<f4'),bpm=boxes('BPM','u1'))
        r.update(stamps=int(keep.sum()),target=int((d['sid']==int(GID)).sum()),header={k:h.get(k)for k in
            'DATE-OBS WCSERR CCDSUM CRVAL1 CRVAL2 GAIN RDNOISE SATURATE L1FWHM AIRMASS SKYBRITE MOONILLF MOONDIST MJD-OBS EXPTIME L1SKYBRTL L1SKYBR L1SKYSIG LINEARITY NONLIN'.split()},
            ordhash=digest(d))
    return d,r
def verify_box(f,receipt):
    with np.load(f,allow_pickle=False)as a:
        assert a.files==['sid','xy','data','bpm'] and digest(a)==receipt['ordhash']
def obtain(phase,proof=None,ids=None):
    f,s=verify()
    z=f[f.role==phase]
    if ids is not None:
        assert set(ids)<=set(z.id)
        z=z[z.id.isin(ids)]
    saved=EXT/phase
    saved.mkdir(parents=True,exist_ok=True)
    rec=D/('retrieval_'+phase)
    rec.mkdir(exist_ok=True)
    for n in z.id:
        allocation(n,phase,proof)
        dest=saved/f'{n}.npz';entry=rec/f'{n}.json'
        if dest.exists() and entry.exists():
            verify_box(dest,json.loads(entry.read_bytes()))
            continue
        for attempt in range(3):
            try:
                d,t=extract(n,phase,proof)
                break
            except (RuntimeError,requests.RequestException):
                if attempt==2:raise
                time.sleep(7*(attempt+1))
        if entry.exists():
            old=json.loads(entry.read_bytes())
            assert all(old[key]==t[key]for key in ['sha','assignment','proof','phase','ordhash'])
        else:put(entry,emit(t))
        if not dest.exists():
            with dest.with_suffix('.tmp').open('wb')as stream:np.savez_compressed(stream,**d)
            dest.with_suffix('.tmp').rename(dest)
        verify_box(dest,t)
        print(n,t['stamps'],t['target'],t['header']['L1FWHM'],flush=True)
        time.sleep(.8)
if __name__=='__main__':
    assert __debug__
    phase=sys.argv[1]
    if phase=='pilot':pilot(7926655)
    elif phase in ['train','other']:obtain(phase,ids=[int(n)for n in sys.argv[2:]] or None)
    elif phase=='closed':obtain(phase,sys.argv[2])
    else:raise ValueError(phase)
