"""Official TESS PRF calibration. No observational image or light curve in these files."""
from geography import *
from astropy.io import fits
from scipy.interpolate import RectBivariateSpline
from functools import lru_cache
import itertools,io,re,shutil
from records import fetch,BeautifulSoup
BASE='https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/'
DIR=Path('models')
Y=[1,513,1025,1536,2048];X=[45,557,1069,1580,2092]
@lru_cache(maxsize=1)
def cached():
    index={}
    for p in sorted((OLD/'data').rglob('tess*-prf-*-*-row*-col*.fits')):
        parts=re.fullmatch(r'tess(\d+)-prf-(\d)-(\d)-row(\d+)-col(\d+).fits',p.name)
        if not parts:continue
        v,c,d,y,x=map(int,parts.groups());era=1 if str(v).startswith('2018')else 4
        index[era,c,d,y,x]=p
    return index
@lru_cache(maxsize=32)
def directory(era,c,d):
    sub=f'start_s{era:04d}/cam{c}_ccd{d}/'
    b=fetch(DIR,f'dir_{era}_{c}_{d}.html',BASE+sub)
    if not b:raise FileNotFoundError(sub)
    out={}
    for a in BeautifulSoup(b,'html.parser').select('a[href]'):
        n=a['href'].split('/')[-1]
        q=re.fullmatch(r'tess(\d+)-prf-(\d)-(\d)-row(\d+)-col(\d+).fits',n)
        if q:
            _,cam,det,y,x=map(int,q.groups());assert c==cam and d==det
            out[y,x]=n
    assert len(out)==25,(sub,len(out))
    return out
def bracket(grid,v):
    idx=min(len(grid)-1,max(1,np.searchsorted(grid,v)))
    a,b=grid[idx-1:idx+1];t=float(np.clip((v-a)/(b-a),0.,1.))
    return ((a,1-t),(b,t))
def model(row):
    c,d,y,x=row.cam,row.ccd,row.row,row.col;era=1 if row.sec<4 else 4
    folder=f'start_s{era:04d}/cam{c}_ccd{d}/';arr=np.zeros((117,117));manifest=[]
    DIR.mkdir(exist_ok=True)
    for (yy,wy),(xx,wx)in itertools.product(bracket(Y,y),bracket(X,x)):
        p=cached().get((era,c,d,yy,xx))
        if p:
            file=p.name;dst=DIR/file;meta=dst.with_suffix('.fits.meta')
            if not dst.exists():
                shutil.copyfile(p,dst)
                meta.write_text(json.dumps(dict(url=BASE+folder+file,sha256=sha(dst),n=dst.stat().st_size,local_calibration_cache=True),indent=1)+'\n')
        else:
            file=directory(era,c,d)[yy,xx];dst=DIR/file;meta=dst.with_suffix('.fits.meta')
            fetch(DIR,file,BASE+folder+file)
        assert sha(dst)==read(meta)['sha256']
        with fits.open(dst,memmap=False)as hd:
            h=hd[0].header;w=hd[0].data
            assert (h['CAM'],h['CCD'],h['CCD_RREF'],h['CCD_CREF'],h['NSAMP'])==(c,d,yy,xx,9)
            assert w.shape==arr.shape and abs(w.sum()-81.)<.1
            arr+=w*wy*wx
        manifest.append(dict(file=file,y=yy,x=xx,weight=wy*wx,sha256=sha(dst),url=BASE+folder+file))
    u=np.arange(-58.,59.)/9.
    spline=RectBivariateSpline(u,u,arr)
    def shape(dx,dy):
        inside=(np.abs(dx)<=u[-1])&(np.abs(dy)<=u[-1])
        return np.where(inside,spline.ev(dy,dx),0.)
    return shape,manifest
def get(args):
    ids=[int(i)for i in args]
    roles=pd.read_csv('roles.csv.gz');results={}
    for row in roles[roles.survey_id.isin(ids)&(roles.role_code!='R')].itertuples():
        f,manifest=model(row);k=f'{row.survey_id}_{row.sec}';results[k]=manifest
        print(k,row.cam,row.ccd,'origin',f(0.,0.),'models',len(manifest),flush=True)
    dst=DIR/('manifest_'+'_'.join(args)+'.json')
    dst.write_text(json.dumps(results,indent=1)+'\n')
if __name__=='__main__':get(sys.argv[1:])
