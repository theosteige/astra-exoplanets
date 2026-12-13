"""Sign-symmetric Kepler Q1–Q17 search for weak trains of roughly Earth-size dips.

Approximate spectral whitening and matched filtering operate per quarter. A
sparse period search combines maxima at compatible integer separations. The
ranks reported here are neither false-alarm nor false-positive probabilities.
"""
from kepler_get import *
from find import kernel,KE,delta,mad,thin,find_peaks,uniform_filter1d,maximum_filter1d
from scipy.fft import rfft,irfft,next_fast_len
from scipy.ndimage import median_filter
from types import SimpleNamespace
from multiprocessing import get_context
from mixed_review import shape
from functools import lru_cache
from collections import defaultdict
KS=Path('kepler_scan')
STEP=.02043365
DT=STEP/2.
BENCH={6444896:'Kepler-1649 c',8120608:'Kepler-186 f',10027247:'Kepler-1229 b',4138008:'Kepler-442 b',6497146:'Kepler-438 b',6106282:'Kepler-440 b',10604335:'Kepler-283 c',11415243:'Kepler-1544 b',9002278:'Kepler-62 f'}
@lru_cache(None)
def catalogue():
    d=pd.read_csv(LAB/'published.csv')
    rows=defaultdict(list)
    for r in d.itertuples():
        if not np.isfinite(r.koi_period+r.koi_time0bk)or r.koi_period<=.09:continue
        rows[r.kepid].append(r)
    return rows
def known(k):
    return [(r.koi_period,r.koi_time0bk,(r.koi_duration if r.koi_duration>0 else 3.)/24)for r in catalogue()[k]if r.kepler_name!=BENCH.get(k,'')]
def flatten(y,w,n):
    good=w>0
    adj=good[:-1]&good[1:]
    std=max(5.,mad(np.diff(y)[adj])*.707107)
    weights=w.copy()
    for step in range(3):
        mu=uniform_filter1d(weights*y,n,mode='nearest')/np.maximum(.012,uniform_filter1d(weights,n,mode='nearest'))
        q=(y-mu)*w
        if step==2:break
        scale=max(std,mad(q[good]))
        weights=w*np.clip(1-(q/(4.6*scale))**2,.002,1.)**2
    return q,std
def series(chunk,d0,mask,inj=None):
    m,t,p,s=chunk
    if len(t)<280:return
    live=np.ones(len(t),dtype=bool)
    for a,b,d in mask:
        live&=abs(delta(t,a,b))>.85*d+STEP*.46
    if live.sum()<240:return
    t=t[live];p=p[live];s=s[live]
    if min(np.median(p),np.median(s))<=0:return
    y=(p/np.median(p)-1)*1.e6
    crowd=m['CROWDSAP']
    y2=(s/np.median(s)-1)*1.e6/np.clip(crowd if crowd else 1.,.15,1.)
    if inj is not None:
        a,b,d,h=inj
        x=h*shape(delta(t,a,b)/d,STEP/d)
        y-=x;y2-=x
    ix=np.rint((t-t[0])/STEP).astype('i')
    if ix[-1]>5250 or np.any(np.diff(ix)<1):return
    w=np.zeros(ix[-1]+1);w[ix]=1.
    adj=w[:-1]*w[1:]>0
    if sum(adj)<150:return
    span=max(47,min(311,int(12*d0/STEP)|1))
    flux=np.zeros_like(w);flux[ix]=y
    other=np.zeros_like(w);other[ix]=y2
    a,sa=flatten(flux,w,span);b,sb=flatten(other,w,span)
    if not np.isfinite(sb)or sb>3.*sa:F=a
    else:
        blend=.72*a+.28*b
        F=np.sign(blend)*np.maximum(0.,abs(blend)-.45*np.maximum(abs(a-b)-2.*sa,0.))
    sd=max(8.,mad(np.diff(F)[adj])*.707107)
    cap=max(8.5*sd,3.6*mad(F[ix]))
    F=np.clip(F,-cap,cap)
    ref=median_filter(F,3,mode='nearest')
    F=ref+np.clip(F-ref,-6.5*sd,6.5*sd)
    n=next_fast_len(len(F)+370,real=True)
    fft=rfft(F*w,n=n)
    pxx=(abs(fft)/sd)**2/max(1.,sum(w))
    smooth=uniform_filter1d(np.minimum(pxx,13.),size=23)
    short=uniform_filter1d(pxx,size=5);spike=maximum_filter1d(pxx,size=3)
    inv=(1.-np.exp(-(np.arange(len(fft))*6.4*d0/(n*STEP))**2))/np.maximum.reduce([np.ones(len(fft))*.90,smooth,.59*short,.16*spike])
    val=irfft(fft*inv,n=n)[:len(F)]
    # Gaps and slowly varying barycentric cadence are handled by interpolation of bin edges.
    centers=np.interp(np.arange(len(w)),ix,t)
    edges=np.r_[centers[0]-.5*STEP,.5*(centers[1:]+centers[:-1]),centers[-1]+.5*STEP]
    g=np.arange(np.ceil(edges[0]/DT),np.floor(edges[-1]/DT)+.1)*DT
    v=np.interp(g,edges,np.r_[0.,np.cumsum(val)]);cc=np.interp(g,edges,np.r_[0.,np.cumsum(w)])
    return (g,v,cc,irfft(inv,n),sd,m['QUARTER'])
def win(a,rad):
    j=np.arange(len(a))
    return a[np.minimum(j+rad,len(a)-1)]-a[np.maximum(j-rad,0)]
@lru_cache(None)
def response(width):
    n=int(np.ceil(width*.5))+3
    x=np.arange(-n,n+1)
    weights=[]
    for off in [0.,.25,.5,.75]:
        def h(q):return np.clip(np.minimum(x+.5+off,q*.5)-np.maximum(x-.5+off,-q*.5),0,1)
        weights.append(.46*h(width)+.27*h(max(1,width-1))+.27*h(width+1))
    w=np.asarray(weights)
    return np.mean([np.correlate(a,a,'full')[len(x)-1:]for a in w],axis=0)
def filter_one(u,width):
    g,v,cc,acf,sd,sec=u
    n=width
    cov=np.clip(win(cc,n)/n,0.,1.)
    flank=win(cc,max(3,n*4))-win(cc,n)
    good=(cov>=.70)&(flank>=1.57*n)
    if sum(good)<50:return None
    num=-.46*win(v,n)-.27*win(v,max(1,n-1))-.27*win(v,n+1)
    a=response(n)
    gain=max(1.e-4,a[0]*acf[0]+2*(a[1:]@acf[1:len(a)]))
    noise=max(.78*np.sqrt(gain)*sd,mad(num[good]))
    z=(num[good]-np.median(num[good]))/noise
    return np.column_stack([g[good],z*np.sqrt(cov[good]),gain/noise*np.sqrt(cov[good]),cov[good],np.full(sum(good),sec)])
def scan(A,rad,lo,hi,sg,seeds=90):
    z=A[:,1]*sg
    peaks=find_peaks(z,distance=max(2,round(1.41*rad)),height=2.12)[0]
    if len(peaks)>seeds:peaks=np.sort(peaks[np.argsort(z[peaks])[-seeds:]])
    if len(peaks)<2:return np.empty((0,len(KE)))
    ind=np.ascontiguousarray(peaks,'i4');res=np.empty((2*len(ind)*len(ind),len(KE)),'d')
    nr=kernel()(A.ctypes.data,len(A),ind.ctypes.data,len(ind),lo,hi,sg,DT,rad*STEP,len(res),res.ctypes.data)
    if nr<0:raise ValueError(nr)
    return res[:nr]
def discover(r,data,inj=None,nmax=12,seeds=90):
    curves=[];mask=known(r.KIC)
    for a in data:
        u=series(a,r.td/24.,mask,inj)
        if u is not None:curves.append(u)
    bucket={1:[],-1:[]}
    widths=sorted(set(max(2,round(c*r.td/(24*STEP)))for c in [.35,.52,.74,.99,1.27,1.61]))
    for rad in widths:
        lo=max(r.hzmin,r.prg*(rad*24*STEP/r.td/1.39)**3)
        hi=min(r.hzmax,r.prg*(rad*24*STEP/r.td/.30)**3)
        if hi<=lo:continue
        parts=[w for w in (filter_one(u,rad)for u in curves)if w is not None]
        if len(parts)<2:continue
        A=np.ascontiguousarray(np.vstack(parts),'d')
        for sg in [1,-1]:
            x=scan(A,rad,lo,hi,sg,seeds)
            x=x[(x[:,8]>=3)&(x[:,11]>=2)]
            if len(x):bucket[sg].extend(thin(x,nmax*2))
    rows=[]
    for sg in bucket:
        for j,y in enumerate(thin(np.asarray(bucket[sg]),nmax)):rows.append([int(r.KIC),sg,j+1]+list(y))
    x=pd.DataFrame(rows,columns=['KIC','sign','rank']+KE)
    x['rp']=np.sqrt(x.depth.astype(float)*1.e-6)*109.076*r.Rad
    x['dr']=x.D*24/(r.td*(x.P/r.prg)**(1/3))
    x['flux']=r.lum/((x.P/365.256)**(4/3)*r.Mass**(2/3))
    return x
def work(r):
    st=time.monotonic();k=r.KIC
    if not kp(k).is_file():return k,-1,0
    data=list(unpack_kepler(r));x=discover(r,data)
    x['cache_sha256']=hashf(kp(k))
    dst=KS/f'{k}.csv.gz'
    save(dst,gzip.compress(x.to_csv(index=False,float_format='%.12g').encode(),compresslevel=3,mtime=0))
    return k,len(x),time.monotonic()-st
def controls():
    rows=[];roster,_=verify()
    for r in roster[roster.control].itertuples(index=False):
        k=r.KIC;st=time.monotonic()
        a=next(q for q in catalogue()[k]if q.kepler_name==BENCH[k])
        p=a.koi_period;b=a.koi_time0bk;d=a.koi_duration/24
        data=list(unpack_kepler(r));x=discover(r,data)
        pos=x[x.sign==1];neg=x[x.sign==-1]
        if not len(pos):continue
        best=pos.iloc[0]
        cand=pos[(abs(pos.P-p)<p*.002)&(abs(delta(pos['T'],p,b))<d*.83)]
        match=cand.iloc[0]if len(cand)else None
        rec=dict(KIC=k,name=BENCH[k],P=p,T=b,D=d,masked=len(known(k)),sectors=len(data),in_window=bool(r.hzmin<=p<=r.hzmax),rank=int(match['rank'])if match is not None else -1,found=match.P if match is not None else np.nan,recovered_z=match.z if match is not None else np.nan,best=best.P,peak_z=best.z,anti_z=neg.iloc[0].z if len(neg)else 0.)
        print(k,rec['name'],rec['in_window'],rec['rank'],round(rec['best'],5),round(rec['peak_z'],2),round(rec['anti_z'],2),round(time.monotonic()-st,1),flush=True)
        rows.append(rec)
    pd.DataFrame(rows).to_csv(LAB/'controls.csv',index=False)
def batch(n,limit):
    x,_=verify();kernel();catalogue()
    done={int(q.name.split('.')[0])for q in KS.glob('*.csv.gz')};raw={int(q.stem)for q in CACHE.glob('*.npz')}
    todo=x[x.KIC.isin(raw-done)&~x.control].iloc[:limit]
    if not len(todo):return
    print(stamp(),len(todo),'outstanding',len(raw-done),flush=True)
    st=time.monotonic()
    if n<=1:res=map(work,todo.itertuples(index=False))
    else:
        pool=get_context('fork').Pool(n)
        res=pool.imap_unordered(work,[SimpleNamespace(**r)for r in todo.to_dict('records')])
    for i,(k,m,elapsed)in enumerate(res,1):
        if i<=5 or i%25==0 or i==len(todo):print(i,k,m,round(elapsed,2),round(time.monotonic()-st,2),flush=True)
    if n>1:pool.close();pool.join()
if __name__=='__main__':
    if sys.argv[1]=='controls':controls()
    else:
        for j in range(int(sys.argv[3]) if len(sys.argv)>3 else 1):batch(int(sys.argv[1]),int(sys.argv[2]))
