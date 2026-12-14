"""Only the older two-minute visits in the immutable allocation."""
from revisit_inventory import *
from revisit_design import cut
from get_lc import read,reduce,save,digest,unpack,sources
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import io,traceback,datetime
LOCK='881164155abec67929d0bf7bb814f458e518112bdf6a8921785256919e86410a'
CACHE=AUDIT/'old'
def compact(tic):return CACHE/(str(tic)+'.npz')
@lru_cache(maxsize=1)
def verify():
    f=HERE/'lock.json'
    assert dig(f)==LOCK
    obj=json.loads(f.read_bytes())
    for name,h in obj['files'].items():assert dig(HERE/name)==h,name
    x=pd.read_csv(HERE/'allocation.csv.gz')
    g=pd.read_csv(HERE/'reserve.csv.gz')
    v=pd.read_csv(HERE/'discovery.csv.gz')
    c=pd.read_csv(HERE/'controls.csv')
    assert len(g)==8389 and len(v)==11246 and len(x)==2457 and len(c)==7
    assert len(v.merge(g,on=['tic','sector']))==0
    vp={};rp={}
    for r in v.itertuples():
        assert 1<=r.sector<=109 and ('-s%04d-%016d-'%(r.sector,r.tic))in r.file and r.file.endswith('-s_lc.fits')
        vp.setdefault(r.tic,{})[r.sector]=r.file
    for r in g.itertuples():rp.setdefault(r.tic,set()).add(r.sector)
    for r in x.itertuples():
        assert cut(r.used)==set(vp[r.tic]) and cut(r.available)==rp[r.tic]
        assert not rp[r.tic]&set(vp[r.tic])
    return x,vp,c
def obtain(tic,s,file,expected=None,remote=False):
    assert verify()[1][tic][s]==file
    prev=OLD/'data/lc'/str(tic)/('%03d.npz'%s)
    if not remote and prev.is_file()and prev.with_suffix('.json').is_file():
        h=json.loads(prev.with_suffix('.json').read_bytes())
        if h.get('file')==file and h.get('extracted_sha256')==dig(prev):
            assert h['TICID']==tic and h['SECTOR']==s and h['BJDREFI']==2457000 and h['TIMESYS']=='TDB' and h.get('BJDREFF',0.)==0
            assert not expected or h['archive_sha256']==expected
            with np.load(prev)as z:d={k:z[k] for k in ['TIME','CADENCENO','PDCSAP_FLUX','SAP_FLUX','QUALITY']}
            m={k:h.get(k)for k in ['TICID','SECTOR','CAMERA','CCD','CROWDSAP','FLFRCSAP','DATA_REL','TIMEDEL','CDPP1_0','TSTART','TSTOP']}
            m.update(sha256=h['archive_sha256'],url=h['archive_url'],filename=file,bytes=h['nbyte'],prior=True,extracted_sha256=h['extracted_sha256'])
            return d,m
    a,m=read(tic,s,file,expected=expected)
    m['prior']=False
    return a,m
def construct(tic,expected=None,remote=False):
    files=verify()[1][tic]
    meta=[];rows=[]
    for s,file in sorted(files.items()):
        a,m=obtain(tic,s,file,None if expected is None else expected[s],remote)
        arr=reduce(a)
        assert abs(m['TIMEDEL']*86400-120.)<.1 and len(m['sha256'])==64
        m['nbin']=len(arr);m['origin']=int(np.floor(arr[0,0])) if len(arr) else 0
        if len(arr):
            arr[:,0]=np.rint((arr[:,0]-m['origin'])*8640000.)
            assert np.all((arr[:,0]>=0)&(arr[:,0]<2**32))
            rows.append(arr)
        meta.append(m)
    v=np.vstack(rows) if rows else np.empty((0,4),'d')
    a={'t':v[:,0].astype('u4'),'p':v[:,1].astype('f4'),'s':v[:,2].astype('f4'),'n':v[:,3].astype('u1')}
    chk=digest(b''.join(z.tobytes()for z in a.values()))
    b=io.BytesIO()
    np.savez_compressed(b,**a,headers=np.frombuffer(json.dumps(meta).encode(),dtype='u1'),check=np.frombuffer(chk.encode(),dtype='u1'))
    return b.getvalue(),meta,chk
def load(tic):
    mask=verify()[1][tic]
    with np.load(compact(tic))as z:
        headers=json.loads(z['headers'].tobytes());chk=z['check'].tobytes().decode()
        x=[z[k] for k in ['t','p','s','n']]
        assert chk==digest(b''.join(a.tobytes()for a in x))
        assert {m['SECTOR']:m['filename']for m in headers}==mask
    t,p,s,n=(a.astype('d')for a in x)
    assert len(t)==len(p)==len(s)==len(n)==sum(m['nbin']for m in headers)
    out=[];i=0
    for m in headers:
        j=i+m['nbin']
        assert m['TICID']==tic and m['SECTOR']in mask
        out.append((m,t[i:j]/8640000+m['origin'],p[i:j],s[i:j],n[i:j]*120.))
        i=j
    return out
def control(r):
    assert r.tic in set(verify()[2].tic)
    a=list(unpack(r.tic))
    assert {m['SECTOR']for m,*_ in a}==cut(r.train)
    return [(m,t,p,s,n*120.)for m,t,p,s,n in a]
def one(tic):
    try:
        if compact(tic).exists():
            load(tic);return 0,0,0,0
        if __import__('shutil').disk_usage('.').free<12.8*2**30:raise RuntimeError('space')
        b,headers,chk=construct(tic)
        save(compact(tic),b)
        return sum(m['bytes']for m in headers if not m['prior']),len(headers),sum(m['prior']for m in headers),len(b)
    except Exception:
        print('failed',tic,traceback.format_exc()[-380:],flush=True)
        return -1,0,0,0
def batch(lo=0,hi=2457,n=4):
    stars=verify()[0].iloc[lo:hi]
    CACHE.mkdir(parents=True,exist_ok=True)
    print('start',datetime.datetime.now(datetime.timezone.utc).isoformat(),lo,hi,n,len(stars),flush=True)
    t0=time.monotonic()
    stats=np.zeros(5)
    with ThreadPoolExecutor(n)as pool:
        for i,(nb,nv,prev,saveb)in enumerate(pool.map(one,stars.tic.tolist()),1):
            stats+=[max(0,nb)*1.e-6,nv,prev,saveb*1.e-6,nb<0]
            if i<=3 or i%20==0 or i==len(stars):print(i,stats.round(1).tolist(),round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':batch(*map(int,sys.argv[1:]))
