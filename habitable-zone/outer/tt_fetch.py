"""Exactly replay old TESS discovery exposures for the timing pilot. No test visits."""
from tt_roster import *
from datetime import datetime,timezone
from astropy.io import fits
from concurrent.futures import ThreadPoolExecutor
import time,requests,shutil,sys,threading,urllib.parse
S=V/'lock.json';BASE=V/'cadence';thread=threading.local()
def utc():return datetime.now(timezone.utc).isoformat()
def digest(b):return hashlib.sha256(b).hexdigest()
def guard():
    if shutil.disk_usage('.').free<13.55*2**30:raise RuntimeError('global space guard')
def verify(code):
    if sha(S)!=code:raise ValueError('supply independent allocation hash')
    s=json.loads(S.read_bytes())
    for n,d in s['files'].items():
        if not Path(n).resolve().is_relative_to(Path.cwd())or sha(n)!=d:raise ValueError(('changed input',n))
    rows=gzrows(V/'visits.csv.gz');assert len(rows)==1051
    assert len({(r['tic'],r['sector'])for r in rows})==len(rows)
    for r in rows:
        assert r['role']=='discovery' and r['method']=='2min' and (r['was_used']=='True' or bool(r['cache']))
        assert len(r['archive_sha256'])==64 and r['archive_url'].startswith('https://stpubdata.s3.amazonaws.com/tess/public/tid/')
        assert r['tic'].isdigit()and r['sector'].isdigit()
    return rows
def path(r):return BASE/r['tic']/(r['sector']+'.npz')
def normalize(t,f,sap,quality=None):
    good=np.isfinite(t+f)&(f>0.)
    if quality is not None:good&=quality==0
    if not np.all(np.diff(t[good])>0.)or min(t[good])<1300 or max(t[good])>5000:raise ValueError('unexpected TESS BTJD')
    arrays=[np.array(x[good],dtype=d)for x,d in zip([t,f,sap],['<f8','<f4','<f4'])]
    return tuple(arrays)
def array_hash(a):return digest(b''.join(q.tobytes()for q in a))
def known(r):
    if not r['cache']:return
    if r['origin']=='previous':
        if H is None:return
        base=H
    else:base=Path.cwd()
    p=base/r['cache']
    if not p.resolve().is_relative_to(base.resolve()):raise ValueError('cache path')
    if not p.exists():return
    buf=p.read_bytes()
    if digest(buf)!=r['extracted_sha256']:raise ValueError('local source changed')
    with np.load(io.BytesIO(buf))as data:
        if r['origin']=='outer':return normalize(*[data[k]for k in ['t','f','raw']])
        return normalize(*[data[k]for k in ['TIME','PDCSAP_FLUX','SAP_FLUX','QUALITY']])
def download(r):
    if not hasattr(thread,'session'):thread.session=requests.Session()
    url=r['archive_url'];fallback='https://archive.stsci.edu/missions/tess/tid/'+url.split('/tess/public/tid/')[1]
    err=[]
    for i,source in enumerate([url,url,fallback]):
        try:
            if i:time.sleep(i)
            q=thread.session.get(source,timeout=(7,55));q.raise_for_status();b=q.content
            if digest(b)!=r['archive_sha256']:raise ValueError('archive SHA mismatch')
            with fits.open(io.BytesIO(b),memmap=False)as f:
                if int(f[0].header['TICID'])!=int(r['tic'])or int(f[0].header['SECTOR'])!=int(r['sector']):raise ValueError('identity')
                h=f[1].header
                if int(h['BJDREFI'])!=2457000 or h['TIMESYS'].upper()!='TDB'or abs(float(h['TIMEDEL'])*86400.-120.)>.02:raise ValueError('time metadata')
                data=normalize(*[f[1].data[k]for k in ['TIME','PDCSAP_FLUX','SAP_FLUX','QUALITY']])
            return data,source
        except (ValueError,requests.RequestException)as e:err.append(str(e)[:96])
    raise ValueError(' '.join(err))
def read_cache(r):
    p=path(r);meta=json.loads(p.with_suffix('.json').read_bytes())
    assert (meta['tic'],meta['sector'],meta['archive_sha256'])==(r['tic'],r['sector'],r['archive_sha256'])
    b=p.read_bytes()
    if digest(b)!=meta['cache_sha256']:raise ValueError('cadence bytes')
    with np.load(io.BytesIO(b))as z:a=normalize(z['t'],z['p'],z['s'])
    if array_hash(a)!=meta['array_sha256']:raise ValueError('cadence payload')
    return meta,a
def fetch(r):
    p=path(r)
    if p.is_file():return read_cache(r)[0]
    guard()
    at=utc()
    try:
        a=known(r);method='existing'
        if a is None:a,method=download(r)
        t,f,s=a
        buf=io.BytesIO();np.savez_compressed(buf,t=t,p=f,s=s);b=buf.getvalue()
        if len(b)>241000:raise ValueError('per-file storage guard')
        m=dict(tic=r['tic'],sector=r['sector'],archive_sha256=r['archive_sha256'],array_sha256=array_hash(a),cache_sha256=digest(b),cache_bytes=len(b),n=len(t),first=at,done=utc(),source=method,reason='')
        p.parent.mkdir(exist_ok=True,parents=True)
        p.with_suffix('.json').write_text(json.dumps(m,sort_keys=True)+'\n')
        p.with_suffix('.part').write_bytes(b);p.with_suffix('.part').replace(p)
        return m
    except (ValueError,OSError,KeyError,AssertionError)as e:return dict(tic=r['tic'],sector=r['sector'],archive_sha256=r['archive_sha256'],array_sha256='',cache_sha256='',cache_bytes=0,n=0,first=at,done=utc(),source='failed',reason=type(e).__name__+': '+str(e)[:154])
def run(code,workers=1):
    rows=verify(code);out=[]
    if not 1<=workers<=2:raise ValueError('bound worker count')
    rows.sort(key=lambda x:(not x['cache'],int(x['tic']),int(x['sector'])))
    with ThreadPoolExecutor(workers)as pool:
        for i,m in enumerate(pool.map(fetch,rows)):
            out.append(m)
            if not m['n']:print('issue',m['tic'],m['sector'],m['reason'][:55],flush=True)
            if (i+1)%50==0:print('reloaded',i+1,'failures',sum(not v['n']for v in out),utc(),flush=True)
            if i>=20 and sum(not v['n']for v in out)>max(20,.12*(i+1)):raise ValueError('excess failures')
    write(V/'receipts.csv.gz',out)
    print('total',len(out),sum(bool(v['n'])for v in out),'samples',sum(v['n']for v in out),'bytes',sum(v['cache_bytes']for v in out),flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 1)
