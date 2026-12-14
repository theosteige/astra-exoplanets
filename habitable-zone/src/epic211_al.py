"""Access released Gaia AF windows and reconstructed images, Kepler field test."""
from epic211_archive import *
import epic211_pull as pull
import requests,zipfile,gzip,os,time
from astropy.io import fits
import pyarrow.parquet as pq
import pyarrow as pa
WORK=RAW/'optical'
OUT=BASE/'gaia_images'
ES='https://gea.esac.esa.int/data-server/data'
CDN='https://cdn.gea.esac.esa.int/Gaia/gdr4/Source_environment/ResidualImage/'
def pre():
    check()
    assert sha(OUT/'registration.md')==(OUT/'registration.sha256').read_text().split()[0]=='71173c0dc75eda030941d77c12027e6baf58c8107da3e749235d780bb1463586'
    WORK.mkdir(exist_ok=True,parents=True)
    pull.SRC=WORK
def datalink(key='EPOCH_IMAGE',ids=(GID,),fmt='fits',label='target',post=False):
    pre()
    assert key in ['EPOCH_IMAGE','RESIDUAL_IMAGE']
    arg=dict(VALID_DATA='false',ID=','.join(map(str,ids)),RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT=fmt,RETRIEVAL_TYPE=key,USE_ZIP_ALWAYS='true')
    p=f'esa/{label}_{key}_{fmt}_{"post"if post else"get"}.zip'
    buf=pull.get(p,ES,arg,post=post,timeout=310)
    if buf:
        with zipfile.ZipFile(io.BytesIO(buf))as z:
            for fn in z.namelist()[:3]:print(fn,len(z.read(fn)),z.read(fn)[:52])
    return buf
def hp(s):
    return format(int(s)>>59,'X')+''.join(str(int(s)>>k &3)for k in range(57,34,-2))
def resource(s):
    p=WORK/'sizes.txt'
    if not p.is_file():
        res=requests.get(CDN+'_data_file_sizes.txt',timeout=40)
        res.raise_for_status()
        put(p,res.content)
    for line in p.read_text().splitlines():
        name,L=line.split()
        base=name.split('region=')[-1].split('/')[0]
        if hp(s).startswith(base):yield CDN+name[2:],int(L)
class HTTPPart(io.RawIOBase):
    def __init__(self,uri,n):
        self.url=uri;self.n=n;self.offset=0
        self.client=requests.Session()
        self.path=WORK/'bulk'/uri.split('/')[-1]
        self.path.mkdir(exist_ok=True,parents=True)
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.offset
    def seek(self,offset,whence=0):
        self.offset=offset+[0,self.offset,self.n][whence]
        assert 0<=self.offset<=self.n
        return self.offset
    def read(self,size=-1):
        i=self.offset;end=min(i+size,self.n) if size>=0 else self.n
        if end<=i:return b''
        p=self.path/f'{i}-{end}.bin';m=p.with_suffix('.meta')
        if p.is_file():
            assert json.loads(m.read_bytes())['sha256']==sha(p)
        else:
            s=now();assert end-i<80_000_000
            print('GET',i,end,flush=True)
            h={'Range':f'bytes={i}-{end-1}','Accept-Encoding':'identity'}
            with self.client.get(self.url,headers=h,stream=True,timeout=(10,90))as r:
                r.raise_for_status()
                assert r.status_code==206 and r.headers['Content-Range']==f'bytes {i}-{end-1}/{self.n}',r.headers
                b=r.content
                assert len(b)==end-i
                put(p,b);put(m,emit(dict(url=self.url,range=h['Range'],sha256=sha(p),utc=s,etag=r.headers.get('ETag'),registration=sha(OUT/'registration.md'))))
        self.offset=end;return p.read_bytes()
def residual(s=GID):
    pre()
    for uri,n in resource(s):
        print(uri,n)
        p=HTTPPart(uri,n);a=pq.ParquetFile(p,pre_buffer=False)
        idx=a.schema.names.index('source_id')
        print('schema',a.schema.names[:26],a.num_row_groups)
        for j in range(a.num_row_groups):
            g=a.metadata.row_group(j);stat=g.column(idx).statistics
            if j==0:print(g.num_rows,stat.has_min_max,stat.min,stat.max,g.total_byte_size)
            if stat and stat.has_min_max and not(stat.min<=int(s)<=stat.max):continue
            f=a.read_row_group(j,columns=['source_id'],use_threads=False)
            ids=f.column(0).to_numpy()
            wh=np.flatnonzero(ids==int(s))
            if not len(wh):continue
            assert len(wh)==1
            print('hit',j,wh)
            tab=a.read_row_group(j,use_threads=False)
            out=WORK/'residual.parquet'
            pq.write_table(tab.slice(int(wh[0]),1),out)
            print(out,sha(out),flush=True)
            return
if __name__=='__main__':
    if sys.argv[1]=='ccd':datalink(post='--post'in sys.argv)
    if sys.argv[1]=='recon':datalink('RESIDUAL_IMAGE',post='--post'in sys.argv)
    if sys.argv[1]=='bulk':residual()
