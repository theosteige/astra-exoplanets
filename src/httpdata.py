"""Shared, bounded and restartable archive access."""
from pathlib import Path
import gzip,hashlib,time,sys,json,requests,threading,os
from urllib3.util.retry import Retry
from requests.adapters import HTTPAdapter
from concurrent.futures import ThreadPoolExecutor,as_completed
from shutil import disk_usage
L=threading.local()
def ses():
    if not hasattr(L,'s'):
        s=requests.Session()
        s.headers.update({'User-Agent':'ArchivalTransitResearch/0.1 (public astronomical data, cached)'})
        for proto in ('https://','http://'):
            s.mount(proto,HTTPAdapter(max_retries=Retry(total=3,backoff_factor=1.3,status_forcelist=[429,500,502,503,504])))
        L.s=s
    return L.s
def sha(v):return hashlib.sha256(v).hexdigest()
def guard(min_gb=28):
    if disk_usage('.').free<min_gb*1024**3:raise RuntimeError('Local storage guard')
def save(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    p=path.with_name(path.name+'.'+str(os.getpid())+'.'+str(threading.get_ident())+'.pending')
    p.write_bytes(data);p.replace(path)
def document(url,path,check=None,gz=False,**params):
    p=Path(path)
    if p.exists():
        buf=p.read_bytes()
        return gzip.decompress(buf) if gz else buf
    guard();r=ses().get(url,timeout=(12,130),**params);r.raise_for_status()
    if check and not check(r.content):raise ValueError('invalid content '+r.url+' '+str(r.content[:100]))
    meta=dict(url=r.url,sha256=sha(r.content),size=len(r.content),timestamp=time.time(),lastmod=r.headers.get('Last-Modified'),etag=r.headers.get('ETag'))
    save(p.with_name(p.name+'.json'),json.dumps(meta,indent=1).encode())
    save(p,gzip.compress(r.content,3) if gz else r.content)
    return r.content
def parallel(work,jobs,n=3):
    failures=[]
    with ThreadPoolExecutor(n) as pool:
        d={pool.submit(work,j):j for j in jobs}
        for p in as_completed(d):
            try:p.result()
            except Exception as ex:
                failures.append(d[p]);print('FAILED',str(d[p])[:140],repr(ex)[:200],flush=True)
                if isinstance(ex,RuntimeError):
                    for fut in d:fut.cancel()
                    raise
    return failures

