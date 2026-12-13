"""Cut out the needed echelle orders from public raw Keck/HIRES images.

Frame-level SHA-256s are retained. Crop before caching to avoid keeping ~1.7 GB of
full frames. The selected wide cross-dispersion strips contain target and sky.
Data and error estimates are for differential diagnostics, not absolute calibration.
"""
from hip_hires_align import *
from hip_koa import KOA
from httpdata import save,sha,guard,ses
from scipy.signal import find_peaks
import io,json,time,sys,warnings
from astropy.io import fits
RAW=KODIR/'strips'
RAW.mkdir(exist_ok=True)
# Fiducial cross-dispersion positions (zero-based), at row 2048.
ORD={1:dict(zip(range(74,92),[35,63,91,118,145,171,196,221,245,269,292,314,336,358,379,400,420,440])),
     3:dict(zip(range(46,55),[140,214,284,351,415,477,536,593,647]))}
def path(r):return RAW/(r.koaid[:-5]+'.npz')
def guess(c,mid,x):
    y=(x-2048.)/1000.
    if c==1:return mid-(10.1-(mid-35.)/235.)*y+1.19*y*y
    return mid-(14.8-(mid-140.)/245.)*y-1.22*y*y
def read(r):
    url=KOA+'getKOA/nph-getKOA?return_mode=json&filehand='+r.filehand
    f=KODIR/r.koaid
    if f.exists():v=f.read_bytes()
    else:
        s=ses().get(url,timeout=(20,140))
        s.raise_for_status()
        v=s.content
    if v[:2]==bytes([31,139]):
        import gzip
        return url,v,gzip.decompress(v)
    assert v.startswith(b'SIMPLE'),(r.koaid,v[:70])
    return url,v,v
def off(z,c):
    # Fit a common shift from peak locations using many orders and samples.
    out=[]
    for x in [740,1360,2050,2680,3310]:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            m=np.nanmedian(z[x-34:x+35,:686],axis=0)
        m[:8]=0.
        m=np.nan_to_num(m,nan=np.nanmedian(m))
        mids=np.array(list(ORD[c].values()))
        target=guess(c,mids,x)
        peaks,g=find_peaks(m,prominence=70,distance=12 if c==1 else 42)
        if not len(peaks):continue
        diff=peaks[:,None]-target[None,:]
        dy=diff[np.argmin(abs(diff),axis=0),np.arange(len(target))]
        out.extend(dy[abs(dy)<8.5 if c==1 else abs(dy)<20.])
    if len(out)<8:raise ValueError(('frame too faint',len(out)))
    return np.median(out),fwidth(np.array(out))
def cut(row):
    f=path(row)
    if f.exists():return
    guard()
    url,payload,buf=read(row)
    rec=dict(url=url,koaid=row.koaid,time=time.time(),sha256=sha(payload),size=len(payload),ccd={},name=row.targname)
    dest={}
    with fits.open(io.BytesIO(buf)) as h:
        assert h[0].header['TARGNAME'].strip().upper()=='HIP8152'
        assert h[0].header['BINNING'].replace(' ','')=='3,1'
        assert len(h)==4
        for c in (1,3):
            z=h[c].data.astype('f8')
            assert z.shape[0]>=4056 and z.shape[1]>=706
            dx,sc=off(z,c)
            g=h[0].header[f'CCDGN0{c}'];rn=h[0].header[f'CCDRN0{c}']
            rec['ccd'][c]=dict(gain=g,rn=rn,offset=dx,scatter=sc,blank=h[c].header.get('BLANK'),shape=z.shape)
            x=np.arange(4056)
            # Exclude overscan edges, retain as a diagnostic.
            dest['bias'+str(c)]=np.nanmedian(z[:len(x),692:-3],axis=1).astype('f4')
            for n,mid in ORD[c].items():
                y=np.rint(guess(c,mid,x)+dx).astype(int)
                half=10 if c==1 else 15
                j=y[:,None]+np.arange(-half,half+1)
                raw=z[x[:,None],np.clip(j,0,z.shape[1]-1)]
                raw[(j<4)|(j>=687)|~np.isfinite(raw)|(raw<0.)|(raw>65534.)]=65535.
                dest['y'+str(n)]=y.astype('i2')
                dest['f'+str(n)]=raw.astype('u2')
    stream=io.BytesIO()
    np.savez_compressed(stream,**dest)
    rec.update(extract_hash=sha(stream.getvalue()),extract_size=len(stream.getvalue()))
    save(f.with_suffix('.json'),json.dumps(rec,indent=1).encode())
    save(f,stream.getvalue())
    print(row.name,row.koaid,round(len(payload)/1e6,2),round(len(stream.getvalue())/1.e6,2),
          [round(float(a['offset']),2) for a in rec['ccd'].values()],flush=True)
def batch(v=None):
    z=meta()
    if v is None:v=range(len(z))
    errors=[]
    for i in v:
        try:cut(z.iloc[i])
        except RuntimeError:raise
        except Exception as e:print('failed',i,repr(e)[:181],flush=True);errors.append(i)
        if len(errors)>4:break
    print('failures',errors,flush=True)
if __name__=='__main__':batch(list(map(int,sys.argv[1:])) or None)
