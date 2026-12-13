"""Look up KELT files in the Archive's plain URL lists. No scripts executed."""
from httpdata import *
import tarfile,io,re,hashlib
from urllib.parse import urlparse
import pandas as pd
D=Path('data/index/coverage');X=Path('data/focused')
TS=[28116365,63698669,80682484,356158613]
T='https://exoplanetarchive.ipac.caltech.edu/'
meta=D/'public_kelt_axes.csv'
def locate():
    if meta.exists():return pd.read_csv(meta)
    ids={}
    for t in TS:
        q=pd.read_csv(D/f'{t}_kelttimeseries.csv.gz')
        ids.update({s.rsplit('_',1)[0]+'_'+orient:t for s,orient in zip(q.kelt_sourceid,q.kelt_orientation)})
    print(ids,flush=True)
    rows=[]
    h=hashlib.sha256()
    u=T+'bulk_data_download/KELT_wget.tar.gz'
    r=ses().get(u,timeout=(12,135));r.raise_for_status()
    h.update(r.content)
    print('received',len(r.content),flush=True)
    saved=False
    rx=re.compile(b'|'.join(re.escape(k.encode())for k in ids))
    with tarfile.open(fileobj=io.BytesIO(r.content),mode='r|gz')as tf:
        for f in tf:
            if not f.isfile():continue
            stream=tf.extractfile(f)
            linebreak=b''
            while b:=stream.read(1024*1024):
                if not saved:print(f.name,b[:208]);saved=True
                b=linebreak+b
                linebreak=b[b.rfind(b'\n')+1:]
                if not rx.search(b):continue
                for ln in b.splitlines():
                    m=rx.search(ln)
                    if not m:continue
                    k=m.group().decode()
                    urls=re.findall(rb'https?://[^\s"\']+',ln)
                    if len(urls)!=1:print(ln[:250]);continue
                    x=urlparse(urls[0].decode())
                    if x.hostname=='exoplanetarchive.ipac.caltech.edu':
                        v=T+x.path.lstrip('/')
                        rows.append(dict(tic=ids[k],kid=k,url=v,group=f.name))
            print('match',len(rows),f.name,flush=True)if len(rows)and 'S32'in f.name else None
    g=pd.DataFrame(rows).drop_duplicates()
    print(len(g))
    if len(g):
        g.to_csv(meta,index=False)
        save(meta.with_suffix('.json'),json.dumps(dict(url=u,ts=time.time(),sha256=h.hexdigest(),size=len(r.content))).encode())
        return g
def get(r):
    u=urlparse(r.url)
    assert u.scheme=='https' and u.hostname=='exoplanetarchive.ipac.caltech.edu'
    f=X/str(r.tic)/'kelt'/Path(u.path).name
    v=document(r.url,f,lambda b:len(b)>130 and not b.lstrip().startswith(b'<'))
    print(r.tic,r.kid,len(v),v[:84],flush=True)
if __name__=='__main__':
    g=locate()
    if g is not None and 'get'in sys.argv:parallel(get,list(g.itertuples(index=False)),2)
