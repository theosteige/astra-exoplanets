"""Two-stage gated acquisition and analysis. Known systems run as controls."""
from tt_ground_score import *
import time,shutil
from concurrent.futures import ThreadPoolExecutor
ARCH=G/'raw';RES=G/'test'
def utc():return datetime.now(timezone.utc).isoformat()
def verify(second_sha,second_commit):
    check_forecast()
    assert re.fullmatch(r'[0-9a-f]{40}',second_commit)and second_commit!=REMOTE
    p=G/'second.json';assert sha(p)==second_sha
    cfg=json.loads(p.read_bytes())
    for f,d in cfg['files'].items():
        assert Path(f).resolve().is_relative_to(Path.cwd())and sha(f)==d
    rows=[r for r in read(G/'roster.csv')if r['select']=='1']
    assert len(rows)==len(set(r['fid']for r in rows))==63
    for r in rows:
        assert r['fid'].isdigit() and r['url']=='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+r['fid']
    return rows
def blobpath(r):return ARCH/(r['fid']+'.gz')
def item(r):
    p=blobpath(r);proof=p.with_suffix('.json')
    key=dict(id=r['id'],tic=r['tic'],fid=r['fid'],url=r['url'],first=utc())
    if proof.exists():
        data=json.loads(proof.read_bytes())
        if data['status']=='ok':
            assert data['sha256']==hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()
            return data
    err=''
    for n in range(3):
        try:
            if shutil.disk_usage('.').free<13.55*2**30:raise RuntimeError('storage guard')
            q=requests.get(r['url'],headers={'User-Agent':'GroundTimingPilot/1.0'},timeout=(12,65));q.raise_for_status()
            b=q.content
            if len(b)<50 or b.lstrip().startswith(b'<'):raise ValueError('non-ASCII table response')
            z=gzip.compress(b,mtime=0,compresslevel=3)
            if sum(f.stat().st_size for f in ARCH.glob('*.gz'))+len(z)>59000000:raise RuntimeError('ground cache storage guard')
            p.write_bytes(z)
            rec=dict(**key,finish=utc(),status='ok',sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),error='')
            proof.write_text(json.dumps(rec,indent=2,sort_keys=True)+'\n')
            return rec
        except (requests.RequestException,OSError,ValueError,RuntimeError)as ex:
            err=type(ex).__name__+': '+str(ex)[:95]
            if n<2 and not isinstance(ex,RuntimeError):time.sleep(1.2+n)
    rec=dict(**key,finish=utc(),status='failed',sha256='',bytes=0,error=err)
    proof.write_text(json.dumps(rec,indent=2,sort_keys=True)+'\n')
    return rec
def fetch(rows):
    with ThreadPoolExecutor(2)as pool:
        results=[]
        for k,x in enumerate(pool.map(item,rows)):
            results.append(x)
            if k%10==0 or not x['bytes']:print('source',k+1,x['fid'],x['status'],flush=True)
    write(RES/'receipts.csv',results)
    return results
def values(rows,receipts):
    got={r['fid']:r for r in receipts}
    data=[];audit=[]
    for r in rows:
        f=got[r['fid']]
        row=dict(id=r['id'],fid=r['fid'],status=f['status'],timekey='',rule='',fluxkey='',unambiguous='',columns='',raw_table='',n='',start='',stop='',error=f['error'])
        if f['status']=='ok':
            blob=gzip.decompress(blobpath(r).read_bytes());assert hashlib.sha256(blob).hexdigest()==f['sha256']
            try:
                t,y,m=parse(r,blob);row.update(m);b=stage(r,t,y,m)
                data.append(b)
            except (ValueError,KeyError,AssertionError,IndexError,TypeError,OverflowError)as e:
                row['status']='omitted';row['error']=type(e).__name__+': '+str(e)[:100]
        audit.append(row)
    write(RES/'parsing.csv',audit)
    print('classification',dict(Counter(q['error']or q['rule']for q in audit)),flush=True)
    return data
def report(blocks):
    table,epochs,summary,results,arrays,decision=summarize(blocks)
    if blocks:write(RES/'geometry.csv',[b.diag for b in blocks])
    if table:write(RES/'scores.csv.gz',table)
    if epochs:write(RES/'cycles.csv',epochs)
    if results:write(RES/'simulations.csv',results)
    if arrays:np.savez_compressed(RES/'draws.npz',**arrays)
    write(RES/'summary.csv',summary)
    (RES/'decision.json').write_text(json.dumps(decision,indent=2,sort_keys=True)+'\n')
    for m in summary:
        if m['variant']=='regular':print(m,flush=True)
    print(decision,flush=True)
def run(second_sha,second_commit):
    rows=verify(second_sha,second_commit)
    if (RES/'completed.json').exists():raise FileExistsError('already evaluated')
    RES.mkdir(exist_ok=True);ARCH.mkdir(exist_ok=True)
    log=RES/'start.json'
    if not log.exists():log.write_text(json.dumps(dict(timestamp=utc(),second=second_sha,first=FORECAST,remote=second_commit),indent=2)+'\n')
    first=json.loads(log.read_bytes());assert first['second']==second_sha and first['remote']==second_commit
    print('start',first,flush=True)
    receipt=fetch(rows);blocks=values(rows,receipt)
    report(blocks)
    output={str(p):sha(p)for p in sorted(RES.glob('*'))if p.is_file()}
    (RES/'completed.json').write_text(json.dumps(dict(**first,finished=utc(),files=output),sort_keys=True,indent=2)+'\n')
if __name__=='__main__':run(*sys.argv[1:])
