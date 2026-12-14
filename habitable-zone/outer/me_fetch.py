"""Read the exact discovery file links authorized by the MEarth lock. No survey cutout or TESS access."""
from pathlib import Path
import hashlib,json,csv,io,os,shutil,sys,time,urllib.parse,requests,gzip,datetime,math
from concurrent.futures import ThreadPoolExecutor
M=Path('mearth');LOCK=M/'allocation.json';D=M/'input';Q=M/'derived'
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(b):return hashlib.sha256(b).hexdigest()
def check(code):
    if sha(LOCK.read_bytes())!=code:raise ValueError('supply a timestamped independent digest')
    a=json.loads(LOCK.read_bytes())
    for filename,d in a['files'].items():
        if sha(Path(filename).read_bytes())!=d:raise ValueError(('changed sealed file',filename))
    return a
def getcsv(n):
    p=M/n
    with (gzip.open(p,'rt')if str(p).endswith('.gz')else p.open()) as f:return list(csv.DictReader(f))
def put(p,b):
    if shutil.disk_usage('.').free<13*2**30+len(b):raise RuntimeError('13 GiB space floor')
    p.parent.mkdir(exist_ok=True,parents=True)
    z=p.with_suffix(p.suffix+'.part');z.write_bytes(b);z.replace(p)
def write(n,rows,cols=None):
    z=io.StringIO();w=csv.DictWriter(z,fieldnames=cols or list(rows[0]));w.writeheader();w.writerows(rows);b=z.getvalue().encode()
    put(M/n,gzip.compress(b,mtime=0) if n.endswith('.gz')else b)
def raw_path(r):return D/r['tm']/(r['tag']+'.txt.gz')
def product(r):
    p=raw_path(r);meta=p.with_suffix('.json');u=r['url'];start=stamp();errs=[]
    if p.exists()and meta.exists():
        b=gzip.decompress(p.read_bytes());doc=json.loads(meta.read_bytes())
        if sha(b)!=doc['sha256']or u!=doc['url']:raise ValueError(u)
        return doc
    loc=urllib.parse.urlparse(u)
    if loc.scheme!='https'or loc.hostname!='lweb.cfa.harvard.edu'or'/lc/'not in loc.path or not u.endswith('.txt')or '..'in u:raise ValueError(u)
    for i in range(3):
        if i:time.sleep(2*i)
        try:
            if shutil.disk_usage('.').free<13.02*2**30:raise RuntimeError('13 GiB space floor')
            resp=requests.get(u,timeout=(12,70),headers={'User-Agent':'CoolHostArchiveStudy/1.0'});resp.raise_for_status()
            b=resp.content
            if b'<html'in b[:512].lower()or len(b)<300:raise ValueError('unexpected MEarth response')
            rawrows=sum(1 for line in b.splitlines()if line.strip()and not line.lstrip().startswith(b'#'))
            if rawrows!=int(r['nmeas']):raise ValueError(('index count mismatch',rawrows,r['nmeas']))
            val=dict(tm=r['tm'],tag=r['tag'],role=r['role'],url=u,start=start,received=stamp(),n=rawrows,size=len(b),sha256=sha(b),attempts=' | '.join(errs))
            put(p,gzip.compress(b,compresslevel=5,mtime=0));put(meta,(json.dumps(val,indent=2)+'\n').encode())
            return val
        except Exception as e:
            if isinstance(e,RuntimeError)and 'floor'in str(e):raise
            errs.append(type(e).__name__+' '+str(e)[:110])
    return dict(tm=r['tm'],tag=r['tag'],role=r['role'],url=u,start=start,received=stamp(),n=0,size=0,sha256='',attempts=' | '.join(errs))
def run(code,limit=None):
    a=check(code);rows=getcsv('links.csv.gz')
    if len(rows)!=a['products']:raise ValueError('roster mismatch')
    selected=rows[:limit] if limit else rows
    results=[]
    with ThreadPoolExecutor(max_workers=2)as pool:
        for i,res in enumerate(pool.map(product,selected),1):
            results.append(res)
            if not res['n']or i%20==0 or i==len(selected):print(i,len(selected),res['tm'],res['n'],res['attempts'][:125],flush=True)
    if not limit:write('products.csv.gz',results)
    print('acquired',sum(bool(r['sha256'])for r in results),sum(r['n']for r in results),'readings',sum(r['size']for r in results),'bytes',flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else None)
