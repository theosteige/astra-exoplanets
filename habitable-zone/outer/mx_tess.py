"""Read the second, independent SPOC and QLP forecast roster only."""
from me_tess import *
from mx_plan import EX,REG,OLD
from me_heads import targets
ET=M/'extra_test';ER=M/'extra_tess'
def guard(code):
    verify(OLD)
    if sha(REG.read_bytes())!=code:raise ValueError('provide independent, pre-access registration hash')
    x=json.loads(REG.read_bytes())
    for n,d in x['files'].items():
        if sha(Path(n).read_bytes())!=d:raise ValueError(n)
    rows=getcsv('extra/files.csv')
    if len(rows)!=126 or len(set((a['tic'],a['sector'])for a in rows))!=126:raise ValueError('extended trial allocation')
    return x,rows
def local(r):
    return ER/r['tic']/f"{int(r['sector']):03d}.npz"
def sites(r):
    if r['mode']=='2min':return urls(r)
    if r['mode']!='qlp'or r['file']!=targets(r)['qlp']:raise ValueError('unknown product')
    return [r['file']]
def extract(r,b):
    if r['mode']=='2min':
        details,arr=decode(r,b);details.update(mode='2min',field='PDCSAP_FLUX')
        return details,arr
    t,s=int(r['tic']),int(r['sector'])
    with fits.open(io.BytesIO(b),memmap=False)as h:
        h0,h1=h[0].header,h[1].header
        if int(h0['TICID'])!=t or int(h0['SECTOR'])!=s:raise ValueError('wrong TIC or sector')
        def header(k,default=None):return h1.get(k,h0.get(k,default))
        if float(header('BJDREFI',header('BJDREF',0)))!=2457000. or float(header('BJDREFF',0.))!=0 or str(header('TIMESYS')).upper()!='TDB':raise ValueError('time basis')
        if len(b)%2880 or not all(hdu_ok(a,b)for a in h if 'CHECKSUM'in a.header):raise ValueError('FITS checksum')
        raw=h[1].data
        field=next(k for k in ['DET_FLUX','KSPSAP_FLUX','PDCSAP_FLUX']if k in raw.names)
        tick,fl,sa,q=[np.array(raw[n])for n in ('TIME',field,'SAP_FLUX','QUALITY')]
        use=(q==0)&np.isfinite(tick+fl+sa)&(fl>0)&(sa>0)
        if not np.all(np.diff(tick[use])>0):raise ValueError('unsorted times')
        dt=np.median(np.diff(tick[np.isfinite(tick)]));cad=1800. if s<=26 else 600. if s<=55 else 200.
        if abs(dt*86400.-cad)>2.:raise ValueError(('cadence',dt,cad))
        if np.nanmin(tick)<1000. or np.nanmax(tick)>5000.:raise ValueError('unexpected TESS timing offset')
        out=io.BytesIO()
        np.savez_compressed(out,t=tick[use].astype('<f8')+2457000.,p=fl[use].astype('<f4'),s=sa[use].astype('<f4'))
        arr=out.getvalue()
        meta=dict(tic=t,sector=s,role=r['role'],start_bjd=float(np.nanmin(tick))+2457000.,end_bjd=float(np.nanmax(tick))+2457000.,crowd=header('CROWDSAP'),cadence=cad/86400.,timeref=header('TIMEREF'),timesys=header('TIMESYS'),n=len(q),nzero=int(sum(use)),archive_sha256=sha(b),extracted_sha256=sha(arr),nbyte=len(b),mode='qlp',field=field)
        return meta,arr
def load(r):
    p=local(r);x=json.loads(p.with_suffix('.json').read_bytes());b=p.read_bytes()
    if sha(b)!=x['extracted_sha256']or int(r['tic'])!=x['tic']or int(r['sector'])!=x['sector']or x['url']not in sites(r):raise ValueError('local receipt')
    with np.load(io.BytesIO(b))as f:return x,tuple(f[k].astype(float)for k in ('t','p','s'))
def fetch(r):
    p=local(r)
    if p.exists():return load(r)[0]
    failures=[];start=stamp();links=sites(r)
    for trial in range(3):
        if trial:time.sleep(2.*trial)
        for link in links:
            if shutil.disk_usage('.').free<13.02*2**30:raise RuntimeError('low space')
            try:
                resp=connection().get(link,timeout=(10,60));resp.raise_for_status();b=resp.content
                if b[:6]!=b'SIMPLE':raise ValueError('not FITS')
            except Exception as e:failures.append(str(e)[:90]);continue
            info,arr=extract(r,b);info.update(url=link,first=start,received=stamp())
            put(p.with_suffix('.json'),(json.dumps(info,indent=1,allow_nan=False)+'\n').encode());put(p,arr)
            return info
    raise RuntimeError((r['tic'],r['sector'],failures))
def prepare(code):
    _,rows=guard(code);out=[]
    with ThreadPoolExecutor(max_workers=2)as pool:
        for i,doc in enumerate(pool.map(fetch,rows)):
            out.append(doc)
            if (i+1)%10==0:print('archived',i+1,stamp(),flush=True)
    write('extra_test/receipt.csv.gz',out)
    print('completed',len(out),sum(r['nzero']for r in out),sum(r['nbyte']for r in out),flush=True)
if __name__=='__main__':prepare(sys.argv[1])
