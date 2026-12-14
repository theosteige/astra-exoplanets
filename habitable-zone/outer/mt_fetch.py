"""Read only enumerated TESS discovery sectors into private study storage."""
from me_tess import decode,connection,urls
from mt_inventory import *
RAW=MT/'input'
def free():
    if shutil.disk_usage('.').free<13.55*2**30:raise RuntimeError('respect 13.5 GiB free space')
def verify(code):
    if sha(SL.read_bytes())!=code:raise ValueError('supply the independent allocation hash')
    a=json.loads(SL.read_bytes())
    for n,d in a['files'].items():
        if sha(Path(n).read_bytes())!=d:raise ValueError(('changed',n))
    r=readcsv(MT/'files.csv')
    if Counter(x['role']for x in r)!=a['roles']:raise ValueError('role count')
    keys={(x['tic'],x['sector'])for x in r};assert len(keys)==len(r)
    return a,r
def location(r):
    if r['role']not in {'discovery','calibration'}or r['method']!='2min':raise ValueError('outside discovery scope')
    return RAW/r['tic']/f"{int(r['sector']):03d}.npz"
def unpack(r):
    p=location(r);b=p.read_bytes();doc=json.loads(p.with_suffix('.json').read_bytes())
    if sha(b)!=doc['extracted_sha256'] or int(r['tic'])!=doc['tic']or int(r['sector'])!=doc['sector']:raise ValueError('bad cache')
    if doc['url']not in urls(r):raise ValueError('wrong archive path')
    if r['previous_sha256']and r['previous_sha256']!=doc['archive_sha256']:raise ValueError('previous product changed')
    with np.load(io.BytesIO(b))as f:obs=tuple(f[k].astype(float)for k in ('t','p','s'))
    return doc,obs
def acquire(r):
    p=location(r);free()
    if p.exists():return unpack(r)[0]
    start=stamp();errors=[]
    if r['previous']:
        old=M/('tess'if r['previous']=='test'else'extra_tess')/r['tic']/p.name
        if old.exists()and old.with_suffix('.json').exists():
            info=json.loads(old.with_suffix('.json').read_bytes())
            if info['archive_sha256']!=r['previous_sha256']:raise ValueError('wrong existing archive bytes')
            raw=old.read_bytes()
            if sha(raw)!=info['extracted_sha256']:raise ValueError('wrong existing extraction')
            source=info['url'];info.pop('mode',None);info.pop('field',None)
            info.update(role=r['role'],first=start,received=stamp(),url=source)
            put(p.with_suffix('.json'),(json.dumps(info,indent=1)+'\n').encode());put(p,raw)
            return unpack(r)[0]
    for attempt in range(3):
        if attempt:time.sleep(2.*attempt)
        for u in urls(r):
            try:
                x=connection().get(u,timeout=(10,70));x.raise_for_status();buf=x.content
                if buf[:6]!=b'SIMPLE':raise ValueError('FITS signature')
            except Exception as e:
                errors.append(str(e)[:80]);continue
            info,raw=decode(r,buf)
            if r['previous_sha256']and info['archive_sha256']!=r['previous_sha256']:raise ValueError('previous product changed')
            info.update(url=u,first=start,received=stamp());free()
            put(p.with_suffix('.json'),(json.dumps(info,indent=1,allow_nan=False)+'\n').encode());put(p,raw)
            return info
    raise RuntimeError((p,errors))
def run(code):
    _,rows=verify(code)
    selected=[r for r in rows if r['role']in ('calibration','discovery')]
    out=[]
    with ThreadPoolExecutor(max_workers=2)as pool:
        for i,m in enumerate(pool.map(acquire,selected)):
            out.append(m)
            if (i+1)%20==0:print('acquired',i+1,stamp(),flush=True)
    dump('sources.csv.gz',out);print('archive',len(out),sum(x['nzero']for x in out),flush=True)
if __name__=='__main__':run(sys.argv[1])
