"""Discovery URLs and product provenance for the independent short/FFI extension."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from functools import lru_cache
from far_plan import *
import get_lc as lc
import hybrid_ffi as hf
import re,threading,time,io,shutil
@lru_cache(maxsize=1)
def authorize(proof):
    stars,v=verify(proof)
    permit={int(t):{} for t in stars.tic}
    for row in v.itertuples():
        if row.role!='early':continue
        assert row.sector not in permit[row.tic]
        permit[row.tic][row.sector]=row
    return {r.tic:r for r in stars.itertuples()},permit
def locate(proof,tic,sector):
    st,early=authorize(proof)
    if tic not in early or sector not in early[tic]:raise PermissionError((tic,sector))
    r=st[tic];v=early[tic][sector]
    assert v.role=='early' and r.tic==v.tic and r.source_id==r.dr3
    return r,v
def candidate_links(proof,tic,sector):
    r,v=locate(proof,tic,sector)
    tid=f'{tic:016d}'
    def pieces(k):return '/'.join(k[i:i+4]for i in range(0,16,4))
    block=pieces(tid);gs=pieces(str(r.source_id)[:14].zfill(16))
    sid=f's{sector:04d}'
    if v.two:
        assert re.fullmatch('tess[0-9]+-'+sid+'-'+tid+'-[0-9]+-s_lc.fits',v.file)
        return [('short',v.file)]
    chip=f'cam{int(v.camera)}-ccd{int(v.ccd)}'
    opts=dict(qlp=f'qlp/{sid}/{block}/hlsp_qlp_tess_ffi_{sid}-{tid}_tess_v01_llc.fits',
       spoc=f'tess-spoc/{sid}/target/{block}/hlsp_tess-spoc_tess_phot_{tid}-{sid}_tess_v1_lc.fits',
       tglc=f'tglc/{sid}/{chip}/{gs}/hlsp_tglc_tess_ffi_gaiaid-{r.source_id}-{sid}-{chip}_tess_v1_llc.fits')
    order=['qlp','spoc','tglc']if r.tmag<=13.49 else ['tglc','spoc','qlp']
    links=[]
    for label in order:
        if (label=='tglc' and sector>55)or(label=='qlp'and r.tmag>=13.8)or(label=='spoc' and sector>96):continue
        home='https://stpubdata.s3.amazonaws.com/mast/hlsp/'if sector<=dict(qlp=98,spoc=81,tglc=55)[label]else 'https://archive.stsci.edu/hlsps/'
        links.append((label,home+opts[label]))
    return links
gate=threading.Lock()
last=0.
def pace():
    global last
    with gate:
        if shutil.disk_usage('.').free<10*2**30:raise RuntimeError('storage guard')
        time.sleep(max(0.,last+.36-time.monotonic()))
        last=time.monotonic()
def key(tic,sector):return W/str(tic)/f'{sector:03d}.npz'
def pack(v,c,x,info,miss,dest):
    b=io.BytesIO()
    receipt=dict(sector=v.sector,tic=v.tic,assignment=c,history=miss,data=info)
    np.savez_compressed(b,t=x[:,0],p=x[:,1].astype('f4'),s=x[:,2].astype('f4'),e=x[:,3].astype('u2'),m=np.frombuffer(fixed(receipt),dtype='u1'))
    lc.save(dest,b.getvalue())
def take(proof,tic,sector):
    r,v=locate(proof,tic,sector)
    dest=key(tic,sector)
    if dest.exists():return 'stored'
    hist=[]
    for tag,tok in candidate_links(proof,tic,sector):
        pace()
        utc=now()
        try:
            if tag=='short':
                a,m=lc.read(tic,sector,tok)
                x=lc.reduce(a);x[:,3]*=120
                assert len(x)>25 and np.all(np.diff(x[:,0])>0)
                m.update(nbin=len(x),p='PDCSAP_FLUX',s='SAP_FLUX')
            else:
                res=lc.session().get(tok,timeout=(10,52))
                res.raise_for_status()
                x,m=hf.parse(r,v,tag,res.content)
                m.update(url=tok,bytes=len(res.content),sha256=lc.digest(res.content))
            assert abs(np.median(x[:,0])-v.midpoint)<23
            m.update(kind=tag,utc=utc)
            pack(v,proof,x,m,hist,dest)
            return tag
        except Exception as exc:
            hist.append(dict(utc=utc,kind=tag,url=tok,status=getattr(getattr(exc,'response',None),'status_code',None),
                reason=type(exc).__name__+' '+str(exc).split(' for url:')[0][:90]))
            if hist[-1]['status']==429:raise RuntimeError('rate limited') from None
    pack(v,proof,np.empty((0,4)),None,hist,dest)
    return 'missing'
def unpack(proof,tic,sector):
    r,v=locate(proof,tic,sector)
    with np.load(key(tic,sector),allow_pickle=False)as z:
        h=json.loads(z['m'].tobytes());m=h['data']
        assert h['assignment']==proof and h['tic']==tic and h['sector']==sector
        arr=tuple(z[k].astype(float) for k in 'tpse')
        assert (len(arr[0])==0 if m is None else int(m['SECTOR'])==sector and len(arr[0])==m['nbin'])
        assert np.all(np.diff(arr[0])>0)
    return h,arr
def records(proof,tic):
    _,early=authorize(proof)
    for sector in sorted(early[tic]):
        h,x=unpack(proof,tic,sector)
        if h['data']:yield h['data'],*x
def simulate(c):
    x,v=verify(c)
    neg=0;pos=0;none=0
    for r in v.itertuples():
        try:k=candidate_links(c,r.tic,r.sector)
        except PermissionError:
            assert r.role!='early'
            neg+=1;continue
        assert r.role=='early'
        pos+=1;none+=int(len(k)==0)
    print('assigned',pos,'forbidden',neg,'no url',none,flush=True)
def worker(c,tic):
    from collections import Counter
    all=authorize(c)[1]
    return dict(Counter(take(c,tic,s)for s in sorted(all[tic])))
if __name__=='__main__':
    assert __debug__
    proof=sys.argv[2]
    xs,allowed=authorize(proof)
    if sys.argv[1]=='verify':simulate(proof)
    elif sys.argv[1]=='fetch':
        lo,hi=map(int,sys.argv[3:5])
        seq=[r for r in xs.values()if lo<=r.order<=hi]
        with ThreadPoolExecutor(max_workers=3)as pool:
            for r,results in zip(seq,pool.map(lambda r:worker(proof,r.tic),seq)):
                print(now(),r.order,r.tic,results,flush=True)
    else:raise ValueError(sys.argv[1])
