"""Retrieve only the exact SPOC 120-s archive products in the signed roster."""
from me_fetch import *
from astropy.io import fits
import re,threading
import numpy as np
TR=M/'test'
TS=M/'tess';FZ=M/'forecast_lock.json'
def verify(code):
    if len(code)!=64 or sha(FZ.read_bytes())!=code:raise ValueError('supply pre-access seal')
    a=json.loads(FZ.read_bytes())
    for filename,d in a['files'].items():
        if sha(Path(filename).read_bytes())!=d:raise ValueError(('changed file',filename))
    check(a['allocation'])
    q=getcsv('derived/tess_files.csv')
    assert len(q)==208 and len(set((r['tic'],r['sector'])for r in q))==208
    return a,q
def path(r):
    ti,s=int(r['tic']),int(r['sector'])
    return TS/str(ti)/f'{s:03d}.npz'
def hdu_ok(h,b):
    info=h.fileinfo()
    i,j=info['hdrLoc'],info['datLoc']+info['datSpan']
    if j>len(b)or j%2880:raise ValueError('invalid FITS block')
    val=int(np.frombuffer(b[i:j],dtype='>u4').sum(dtype='u8'))
    while val>>32:val=(val>>32)+(val&0xffffffff)
    return val==0xffffffff
def decode(r,b):
    t,s=int(r['tic']),int(r['sector'])
    with fits.open(io.BytesIO(b),memmap=False)as h:
        h0,h1=h[0].header,h[1].header
        if int(h0['TICID'])!=t or int(h0['SECTOR'])!=s:raise ValueError('wrong TIC or sector')
        if int(h1['BJDREFI'])!=2457000 or float(h1.get('BJDREFF',0.))!=0 or str(h1['TIMESYS']).upper()!='TDB':raise ValueError('time basis')
        if abs(h1['TIMEDEL']*86400.-120.)>.5:raise ValueError('cadence')
        if len(b)%2880 or not all(hdu_ok(a,b)for a in h if 'CHECKSUM'in a.header):raise ValueError('FITS checksum')
        raw=h[1].data
        tick,fl,sa,q=[np.array(raw[n])for n in ('TIME','PDCSAP_FLUX','SAP_FLUX','QUALITY')]
        use=(q==0)&np.isfinite(tick+fl+sa)&(fl>0)&(sa>0)
        if not np.all(np.diff(tick[use])>0):raise ValueError('unsorted times')
        out=io.BytesIO()
        np.savez_compressed(out,t=tick[use].astype('<f8')+2457000.,p=fl[use].astype('<f4'),s=sa[use].astype('<f4'))
        arr=out.getvalue()
        meta=dict(tic=t,sector=s,role=r['role'],start_bjd=h1['TSTART']+2457000.,end_bjd=h1['TSTOP']+2457000.,crowd=h1.get('CROWDSAP'),cadence=h1['TIMEDEL'],timeref=h1.get('TIMEREF'),timesys=h1['TIMESYS'],n=len(q),nzero=int(sum(use)),archive_sha256=sha(b),extracted_sha256=sha(arr),nbyte=len(b))
        return meta,arr
def urls(r):
    ti=f"{int(r['tic']):016d}";s=int(r['sector']);f=r['file']
    if not re.fullmatch(fr'tess\d{{13}}-s{s:04d}-{ti}-\d{{4}}-s_lc\.fits',f):raise ValueError('unexpected filename')
    tail=f's{s:04d}/'+'/'.join(ti[i:i+4]for i in range(0,16,4))+'/'+f
    return ['https://stpubdata.s3.amazonaws.com/tess/public/tid/'+tail,'https://archive.stsci.edu/missions/tess/tid/'+tail,'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/'+f]
def read(r):
    p=path(r);x=json.loads(p.with_suffix('.json').read_bytes());b=p.read_bytes()
    if sha(b)!=x['extracted_sha256']or int(r['tic'])!=x['tic']or int(r['sector'])!=x['sector']or x['url']not in urls(r):raise ValueError('local receipt')
    with np.load(io.BytesIO(b))as f:return x,tuple(f[k].astype(float)for k in ('t','p','s'))
_tls=threading.local()
def connection():
    if not hasattr(_tls,'http'):
        ses=requests.Session()
        ses.headers.update({'User-Agent':'MEarthForecastAudit/1.0 research through public STScI archives'})
        _tls.http=ses
    return _tls.http
def one(r):
    p=path(r)
    if p.exists():return read(r)[0]
    failures=[];start=stamp()
    for link in urls(r):
        if shutil.disk_usage('.').free<13.02*2**30:raise RuntimeError('low space')
        try:
            resp=connection().get(link,timeout=(10,60));resp.raise_for_status();b=resp.content
            if b[:6]!=b'SIMPLE':raise ValueError('not FITS')
            info,arr=decode(r,b);info.update(url=link,first=start,received=stamp())
            put(p.with_suffix('.json'),(json.dumps(info,indent=1,allow_nan=False)+'\n').encode());put(p,arr)
            return info
        except Exception as e:failures.append(str(e)[:70])
    raise RuntimeError((r['tic'],r['sector'],failures))
def acquire(code):
    _,rows=verify(code);out=[]
    with ThreadPoolExecutor(max_workers=2)as pool:
        for i,doc in enumerate(pool.map(one,rows)):
            out.append(doc)
            if (i+1)%10==0:print('archived',i+1,stamp(),flush=True)
    write('test/receipt.csv.gz',out)
    print('completed',len(out),sum(r['nzero']for r in out),sum(r['nbyte']for r in out),flush=True)
if __name__=='__main__':acquire(sys.argv[1])
