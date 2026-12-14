"""Second discovery-only detector check on original FFI photometry.
Build disjoint two-fold regressors for TARS and TGLC in spacecraft exposure time.
"""
from collections import defaultdict
from detector import earth
from scan import *
from geography import xyz
from scipy.ndimage import gaussian_filter1d
import hashlib,warnings
CROSS=Path('cross_basis')
def side(g):
    return hashlib.sha256(f'{g}/cross'.encode()).digest()[0]%2
def direction(r):
    return xyz(r.ra,r.dec)[0]
def times(t,r,R,te):
    # Three support times span a visit, removing differential barycentric delay.
    z=(t-te)[:,None]/17.
    return t-(R[0]+z*R[1]+z*z*R[2])@direction(r)

def construct(s,c,ldata,part,stars):
    chosen=[];c0=[]
    for g,r,h in ldata:
        if side(g)==part:continue
        p,f=paths(g)
        with np.load(p)as d:u=d[str(s)]
        curve=build(g,u,s,c,h)
        if not curve or mad(curve.y)>curve.sig*1.65:continue
        chosen.append(g);c0.append((curve,r))
        if len(c0)>=64:break
    if len(c0)<12:return
    te=float(np.median(c0[0][0].time))
    rm,r0,rp=earth(te-17.),earth(te),earth(te+17.)
    R=np.stack([r0,(rp-rm)/2,(rp+rm)/2-r0])
    cadence=1800 if s<=26 else 600 if s<=55 else 200
    dt=cadence/86400.
    dates=[times(q.time,r,R,te)for q,r in c0]
    left=min(z[0]for z in dates);n=round((max(z[-1]for z in dates)-left)/dt)+4
    if n>35000:return
    arr=np.full((n,len(chosen)),np.nan,dtype='f4');ccds=[]
    for j,((curve,r),t)in enumerate(zip(c0,dates)):
        kk=np.rint((t-left)/dt).astype('i4')
        assert not np.any(kk<0)and np.max(kk)<n
        if len(np.unique(kk))<.99*len(kk):return
        v=np.clip(curve.y/curve.sig,-4.0,4.0)
        arr[kk,j]=v;ccds.append(curve.ccd)
    # Center each time series relative to a nine-hour smoothed level.
    w=np.isfinite(arr);arr=np.nan_to_num(arr)
    width=.15/dt
    arr-=w*gaussian_filter1d(arr,width,axis=0)/np.maximum(gaussian_filter1d(w.astype('f4'),width,axis=0),.05)
    live=w.sum(axis=1)
    valid=live>=max(7,.55*len(chosen))
    if valid.sum()<200:return
    arr[~valid]=0.
    med=arr.sum(axis=1)/np.maximum(1,live)
    # Use modes supported above the detector's white-noise floor only.
    x=arr-w*med[:,None]
    val,V=np.linalg.eigh(x.T@x)
    which=np.flatnonzero(val>1.8*np.median(val))[-3:]
    X=np.column_stack([med,x@V[:,which]])
    X/=np.maximum(X[valid].std(axis=0),1.e-9)
    ccds=np.asarray(ccds,dtype='u1')
    partial=np.zeros((n,4),dtype='f4')
    for k in range(1,5):
        ix=ccds==k
        if ix.sum()<8:continue
        good=w[:,ix].sum(axis=1)
        partial[:,k-1]=x[:,ix].sum(axis=1)/np.maximum(1,good)
        partial[good<6,k-1]=0.
    dst=CROSS/f'{s}_{c}_{part}.npz'
    np.savez_compressed(dst,offset=left,dt=dt,te=te,R=R,good=valid,X=X.astype('f4'),partial=partial,ids=np.array(chosen,dtype=np.int64))
    assert all(side(g)!=part for g in chosen)
    return dict(k=len(chosen),modes=len(which),n=int(valid.sum()),role='D'if s<=55 else'T',sha256=sha(dst))
def run(upper):
    start=time.monotonic();w=jobs();groups=defaultdict(list);proof={}
    CROSS.mkdir(exist_ok=True);manifest=CROSS/'manifest.json'
    if manifest.exists():raise SystemExit('Detector bank already exists')
    for g,(row,ls)in list(w.items())[:upper]:
        p,f=paths(g);assert p.exists()and f.exists()
        if Path(f'forecasts/{g}.json').exists()or Path(f'reserve/{g}_attempt.json').exists():continue
        m=read(f);assert m['split']==SPLIT
        if m['skip']:continue
        assert sha(p)==m['npz_sha256']
        for s,c,h,k in ls:
            if str(s)not in m['sectors']:continue
            assert k==m['sectors'][str(s)]['role']and k in ('D','T')
            groups[s,c].append((g,row,h))
    for j,((s,c),ls)in enumerate(sorted(groups.items())):
        if len(ls)<12:continue
        rows=sorted(ls,key=lambda a:(a[1].tmag,a[0]))
        for part in [0,1]:
            out=construct(s,c,rows,part,proof)
            if out:proof[f'{s}_{c}_{part}']=out
        if j%35==0:print(s,c,len(proof),round(time.monotonic()-start,2),flush=True)
    res=dict(split=SPLIT,upper=upper,selection='two complementary deterministic folds',utc=utc(),banks=proof,program=sha(__file__))
    manifest.write_text(json.dumps(res,indent=1)+'\n')
    print('BANKS',len(proof),'TARS',sum(x['role']=='T'for x in proof.values()),round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
