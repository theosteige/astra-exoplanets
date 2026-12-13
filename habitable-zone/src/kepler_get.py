"""Obtain selected Kepler long-cadence discovery quarters only.

The files in this cache contain original timestamps quantized to 0.0864 s,
quality-zero SAP flux and PDCSAP flux unaltered at single precision. Re-read
the original FITS for final timing, centroid and pixel diagnostics.
"""
from kepler_design import *
from get_lc import session,save,digest,fits,ThreadPoolExecutor,as_completed,shutil,re,os
CACHE=Path('kepler_cache')
def kp(k):return CACHE/f'{k}.npz'
def fetch_one(k,q,dates,expected=None):
    target=f'{k:09d}';prefix=target[:4]
    fn=f'kplr{target}-{dates[q]}_llc.fits'
    loc=f'lightcurves/{prefix}/{target}/{fn}'
    urls=['https://stpubdata.s3.amazonaws.com/kepler/public/'+loc,'https://archive.stsci.edu/missions/kepler/'+loc]
    errors=[]
    for url in urls:
        try:
            r=session().get(url,timeout=(9,60))
            if r.status_code==404:errors.append('404');continue
            r.raise_for_status()
            b=r.content
            etag=r.headers.get('ETag','').strip('"')
            if re.fullmatch('[a-f0-9]{32}',etag) and hashlib.md5(b).hexdigest()!=etag:raise IOError('MD5')
            if not b.startswith(b'SIMPLE')or len(b)%2880:raise IOError('FITS')
            break
        except Exception as e:
            errors.append(str(e)[:120])
    else:
        if set(errors)=={'404'}:return None
        raise IOError(errors)
    hsh=digest(b)
    if expected and hsh!=expected:raise ValueError('Kepler FITS digest changed')
    with fits.open(io.BytesIO(b),memmap=False)as hd:
        ph,h=hd[0].header,hd[1].header
        if ph['KEPLERID']!=k or ph['QUARTER']!=q or ph['OBSMODE'].lower().strip()!='long cadence':raise ValueError('identity')
        if h['BJDREFI']!=2454833 or h['TIMESYS']!='TDB' or h.get('BJDREFF',0)!=0:raise ValueError('timescale')
        ncheck=0
        for z in hd:
            if 'CHECKSUM' not in z.header:continue
            w=z.fileinfo()
            v=int(np.frombuffer(b[w['hdrLoc']:w['datLoc']+w['datSpan']],dtype='>u4').sum(dtype='u8'))
            while v>>32:v=(v>>32)+(v&0xffffffff)
            if v!=0xffffffff:raise IOError('checksum')
            ncheck+=1
        a=hd[1].data
        t=a['TIME'].astype('d');p=a['PDCSAP_FLUX'].astype('f4');s=a['SAP_FLUX'].astype('f4')
        i=(a['SAP_QUALITY']==0)&np.isfinite(t)&np.isfinite(p)&np.isfinite(s)
        if np.any(np.diff(t[i])<=0.):raise ValueError('time order')
        meta={k:h.get(k)for k in ['CROWDSAP','FLFRCSAP','TIMEDEL','TSTART','TSTOP']}
        meta.update({k:ph.get(k)for k in ['KEPLERID','QUARTER','SEASON','CHANNEL','MODULE','OUTPUT','KEPMAG','DATA_REL','RA_OBJ','DEC_OBJ']})
        meta.update(url=url,utc=stamp(),bytes=len(b),sha256=hsh,checksums=ncheck,rows=len(t),valid=int(sum(i)))
        return meta,t[i],p[i],s[i]
def obtain(r,plan):
    k=r.KIC;dest=kp(k)
    if dest.is_file():return (0,0,0)
    train=list(map(int,r.train.split()));hold=set(map(int,r.test.split()))
    assert set(train).isdisjoint(hold)
    assert sorted(train+list(hold))==[j+1 for j,v in enumerate(r.st_quarters)if v=='1']
    if shutil.disk_usage('.').free<14*2**30:raise RuntimeError('disk budget')
    rec=[];data=[];miss=[];sz=0
    for q in train:
        part=fetch_one(k,q,plan['quarter_dates'])
        if part is None:miss.append(q);continue
        h,t,f,s=part
        rec.append(h);data.append((t,f,s));sz+=h['bytes']
    origin=0.
    tx,px,sx=[np.concatenate(v) for v in zip(*data)]if data else (np.empty(0),np.empty(0),np.empty(0))
    if len(tx):
        assert min(tx)>0 and max(tx)<4090
    bundle=dict(kic=k,train=train,missing=miss,records=rec)
    stream=io.BytesIO()
    np.savez_compressed(stream,t=np.rint(tx*1.e6).astype('u4'),p=px.astype('f4'),s=sx.astype('f4'),m=np.frombuffer(json.dumps(bundle).encode(),dtype='u1'))
    save(dest,stream.getvalue())
    return len(rec),len(miss),sz
def unpack_kepler(r):
    with np.load(kp(r.KIC))as a:
        x=json.loads(a['m'].tobytes());t=a['t'].astype('d')/1.e6;f=a['p'].astype('d');s=a['s'].astype('d')
    assert r.KIC==x['kic'] and x['train']==list(map(int,r.train.split()))
    assert sorted(x['missing']+[m['QUARTER']for m in x['records']])==sorted(x['train'])
    i=0
    for m in x['records']:
        j=i+m['valid'];yield m,t[i:j],f[i:j],s[i:j];i=j
    assert i==len(t)
def batch(lo,hi,n):
    x,plan=verify()
    sub=x.iloc[lo:hi]
    rows=[r for r in sub.itertuples(index=False)if not kp(r.KIC).is_file()]
    print(stamp(),'targets',len(rows),'workers',n,flush=True)
    start=time.monotonic();count=0;miss=0;nb=0;bad=[]
    with ThreadPoolExecutor(n) as pool:
        for k in range(0,len(rows),max(50,n*4)):
            work={pool.submit(obtain,r,plan):r.KIC for r in rows[k:k+max(50,n*4)]}
            for i,f in enumerate(as_completed(work),1):
                try:
                    got,no,sz=f.result()
                    count+=got;miss+=no;nb+=sz
                except Exception as e:
                    print('error',work[f],str(e)[:160],flush=True)
                    bad.append(work[f])
                    if isinstance(e,(RuntimeError,AssertionError,ValueError))or len(bad)>max(4,.05*(k+i)):
                        for q in work:q.cancel()
                        raise
                done=i+k
                if done<10 or done%25==0 or done==len(rows):
                    dt=time.monotonic()-start
                    print(done,count,miss,len(bad),round(dt,2),round(nb/1.e6/dt,2),'MB/s',round(shutil.disk_usage('.').free/2**30,2),'GiB free',flush=True)
    print('done',stamp(),count,'missing',miss,'failures',bad,flush=True)
if __name__=='__main__':batch(*map(int,sys.argv[1:4]))
