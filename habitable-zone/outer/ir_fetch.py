"""Retrieve only the discovery observations covered by the independently stamped allocation."""
from pathlib import Path
import hashlib,json,csv,io,os,shutil,sys,time,urllib.parse,requests,gzip,datetime
P=Path('infr');R=P/'gj';LOCK=P/'allocation.json'
def sha(b):return hashlib.sha256(b).hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def guard(code):
    b=LOCK.read_bytes()
    if sha(b)!=code:raise ValueError('supply independently timestamped allocation digest')
    a=json.loads(b)
    for f,h in a['files'].items():
        if sha(Path(f).read_bytes())!=h:raise ValueError(('changed input',f))
    return a
def put(p,b):
    if shutil.disk_usage('.').free<13*2**30+len(b):raise RuntimeError('disk floor')
    p.parent.mkdir(exist_ok=True,parents=True)
    q=p.with_suffix(p.suffix+'.part');q.write_bytes(b);q.replace(p)
def get(k,m):
    p=R/'raw'/(k+'.txt.gz');meta=p.with_suffix('.json')
    if p.exists()and meta.exists():
        b=gzip.decompress(p.read_bytes())
        if sha(b)!=json.loads(meta.read_bytes())['sha256']:raise ValueError(k)
        return b
    start=now();err=[]
    for site in m['urls']:
        try:
            r=requests.get(site,timeout=(12,90),headers={'User-Agent':'DisjointCoolHostArchive/1.0'})
            r.raise_for_status();b=r.content
            if k.startswith('spitzer'):
                if b'BJD'not in b or b'NFlux'not in b:raise ValueError('no VizieR schema')
                records=[x for x in b.decode('utf-8','replace').splitlines()if x.strip()and not x.startswith('#')and '\t'in x]
                if len(records)-3!=m['rows']:raise ValueError(('unexpected row count',len(records)-3))
            else:
                if 'md5:'+hashlib.md5(b).hexdigest()!=m['checksum']or len(b)!=m['size']:raise ValueError('Zenodo checksum')
            put(p,gzip.compress(b,mtime=0))
            put(meta,(json.dumps(dict(key=k,start_utc=start,end_utc=now(),url=r.url,sha256=sha(b),bytes=len(b),attempts=err),indent=2)+'\n').encode())
            return b
        except Exception as e:err.append(dict(url=site,reason=str(e)[:130]))
    raise RuntimeError((k,err))
def run(code):
    a=guard(code)
    for k,v in a['discovery'].items():
        b=get(k,v);print(k,len(b),sha(b),flush=True)
if __name__=='__main__':run(sys.argv[1])
