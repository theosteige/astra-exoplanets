"""Retrieve a fresh subset of assigned HZ discovery visits from MAST on AWS.

Only the transport and visit priorities change. The existing URL builder
checks the frozen survey roles before any request and parse checks each FITS.
The public S3 inventory on 13 Dec 2026 ends at S55, S81 and S98 for TGLC,
TESS-SPOC and QLP respectively. Only the STScI origin supplies later sectors.
"""
import hybrid_ffi as hf
from hybrid_ffi import np,pd,ThreadPoolExecutor,as_completed,Path,sys,hashlib
import time,shutil,datetime,io,json,re
CLOUD='https://stpubdata.s3.amazonaws.com/mast/hlsp/'
ORIGIN='https://archive.stsci.edu/hlsps/'
LIMIT={'qlp':98,'spoc':81,'tglc':55}
def predictions(x):
    q=x[(x.nf>0)&(x.group!='control')].reset_index(drop=True).iloc[6000:].copy()
    # Exposure and coverage estimates only. Use no flux, pipeline peaks or
    # field-specific success rates from the additional stars.
    def credit(r):
        return sum((1. if s<=55 else .85 if s<=86 and r.tmag<=13.49 else .57 if s<=86 else .7 if s<=104 and r.tmag<13.8 else .02)for s in map(int,r.ffi_train.split()))
    q['ffi_eq']=[credit(r)for r in q.itertuples(index=False)]
    tr=q.ntrain-q.nf+q.ffi_eq
    valid=q.ntest-q.nh+.57*q.nh
    per=q.d1*np.sqrt(.71*q.td*19/q.prg)/q.hrnoise
    q['train_1r']=per*np.sqrt(tr)
    q['test_1r']=per*np.sqrt(valid)
    q['viable']=np.minimum(q['train_1r']/7.9,q['test_1r']/4.55)
    q['merit']=np.log(q['viable'].clip(.01,1.25))+.24*np.log((tr*19/q.prg).clip(.25,6.))+.19*np.log((valid*19/q.prg).clip(.25,3.))-.06*q.nf.clip(0,7)-.23*q.auto-.14*(q.ruwe>1.2)+.1*(q.group=='single')
    return q.sort_values(['merit','tic'],ascending=[False,True])
def download(r,seq):
    p=hf.loc(r.tic)
    if p.is_file():return (0,0,0,0)
    if shutil.disk_usage('.').free<13.76*2**30:raise RuntimeError('disk space')
    errors=[];records=[];parts=[];nbytes=0;hits=0
    for sec,v in sorted(seq.items()):
        for lab,link in hf.urls(r,v):
            assert link.startswith(ORIGIN)
            use=sec<=LIMIT[lab]
            remote=CLOUD+link[len(ORIGIN):] if use else link
            for url in ([remote,link]if use else[link]):
                try:
                    res=hf.session().get(url,timeout=(10,40))
                    res.raise_for_status()
                    buf=res.content;etag=res.headers.get('ETag','').strip('"')
                    if re.fullmatch('[a-fA-F0-9]{32}',etag)and hashlib.md5(buf).hexdigest()!=etag.lower():raise IOError('etag')
                    curve,info=hf.parse(r,v,lab,buf)
                    info.update(kind=lab,url=url,bytes=len(buf),sha256=hf.digest(buf),utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
                    parts.append(curve);records.append(info);nbytes+=len(buf);hits+=int(url.startswith(CLOUD))
                    break
                except Exception as exc:
                    errors.append((sec,lab,url.split('/')[2],type(exc).__name__,str(exc).split(' for url:')[0][:110]))
                    # A mirrored 404 is not proof of an empty visit at the archive.
                    if url==link:break
            if records and records[-1]['SECTOR']==sec:break
    obs=np.vstack(parts)if parts else np.empty((0,4),'d')
    header=dict(tic=int(r.tic),allowed=sorted(seq),records=records,errors=errors)
    tmp=io.BytesIO();np.savez_compressed(tmp,t=obs[:,0],p=obs[:,1].astype('f4'),q=obs[:,2].astype('f4'),exp=obs[:,3].astype('u2'),m=np.frombuffer(json.dumps(header).encode(),dtype='u1'))
    hf.save(p,tmp.getvalue())
    return len(parts),len(seq)-len(parts),nbytes,hits
def run(lo,hi,workers):
    x,seq=hf.check_inputs()
    q=predictions(x).iloc[lo:hi]
    hf.FF.mkdir(exist_ok=True,parents=True)
    todo=[r for r in q.itertuples(index=False)if not hf.loc(r.tic).is_file()]
    print('rank range',lo,hi,'todo',len(todo),'total visits',sum(r.nf for r in todo),flush=True)
    print(q.groupby('group')[['prg','rad','nf','train_1r','test_1r','viable']].median().round(3),flush=True)
    stats=np.zeros(4,dtype='i8');start=time.monotonic()
    with ThreadPoolExecutor(workers)as pool:
        for a in range(0,len(todo),100):
            results={pool.submit(download,r,seq[r.tic]):r.tic for r in todo[a:a+100]}
            for i,j in enumerate(as_completed(results),a+1):
                stats+=np.array(j.result())
                if i%40==0 or i==len(todo)or i<6:
                    k,b,n,h=stats;dt=time.monotonic()-start
                    print(i,'got',k,'missing',b,'AWS',h,'time',round(dt,1),'MB/s',round(n/dt/1e6,2),'free',round(shutil.disk_usage('.').free/2**30,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:4]))
