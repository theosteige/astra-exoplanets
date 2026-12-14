"""MEarth-only signed discovery trials, no reserve data or telescope metadata needed."""
import ctypes,subprocess
from me_score import *
@lru_cache(None)
def engine():
    p=Path('me_engine.cpp');dst=M/'engine.so'
    local=(M/'compiler').resolve();local.mkdir(exist_ok=True)
    if not dst.exists()or dst.stat().st_mtime_ns<p.stat().st_mtime_ns:
        env=dict(os.environ,TMPDIR=str(local),CLANG_MODULE_CACHE_PATH=str(local))
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-shared','-fPIC',str(p),'-o',str(dst)],check=True,env=env)
    f=ctypes.CDLL(str(dst.resolve())).findloops;f.restype=ctypes.c_longlong
    i=ctypes.c_int;d=ctypes.c_double
    ints=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS');dbl=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    f.argtypes=[i,ints,dbl,dbl,i,ints,i,d,d,d,d,i,dbl]
    return f
def masked(tm,z):
    tid=roster()[1][tm]['tic'];g=np.ones(len(z),bool)
    for r in getcsv('known_mask.csv'):
        if r['tic']!=tid:continue
        p=float(r['period']);ep=float(r['epoch']);duration=float(r['duration'])
        # Include possible secondary eclipses of catalogued short-period objects.
        for offset in [0.,.5]:
            g&=abs(phase(z[:,0],ep+offset*p,p))>1.45*duration/24.
    return z[g]
def anchors(q,sign,limit):
    r=np.flatnonzero((q.z*sign>=1.95)&(q.n>=2)&(q.frac>.20))
    ii=[];seen=set()
    for i in r[np.argsort(-sign*q.z[r],kind='stable')]:
        if q.u[i]in seen:continue
        seen.add(q.u[i]);ii.append(i)
        if len(ii)>=limit:break
    return np.array(sorted(ii),np.int32)
def runpass(tm,b,s,limit=18,keep=90):
    pin,pout,rad,mass=[float(s[v])for v in ('pin','pout','rad','mass')]
    tau=24.*.0756*rad*mass**(-1./3.)
    cc=centers(b);allrows=[];stats=[]
    if len(cc)<10:return [],[]
    for h in DURS:
        lo=max(pin,(h/tau/1.30)**3);hi=min(pout,(h/tau/.30)**3)
        if hi<lo:continue
        a=maps(b,h,cc)
        for sign in (1,-1):
            ia=anchors(a,sign,limit)
            arr=np.zeros((keep,16))
            trials=engine()(len(a.cc),np.ascontiguousarray(a.cc,dtype=np.int32),np.ascontiguousarray(a.z),np.ascontiguousarray(a.w),len(ia),ia,sign,lo,hi,BIN,h,keep,arr)
            stats.append(dict(tm=tm,tic=s['tic'],duration=h,sign=sign,n=len(a.cc),lo=lo,hi=hi,scale=a.scl,nanchor=len(ia),ntrials=trials,best=arr[0,0]))
            candidate=[]
            for row in arr[arr[:,0]>0.]:
                score,t0,p,ai,aj,nq,ne,r2,n3,rev,z,dep,err,dom,chi,loo=row
                t0+=b.origin
                if any(abs(p-q['period'])<h/24.*p/(b.t[-1]-b.t[0])and abs(phase(t0,q['epoch'],q['period']))<.65*h/24. for q in candidate):continue
                rp=109.076*rad*math.sqrt(max(0.,sign*dep/1.e6))
                candidate.append(dict(tm=tm,tic=s['tic'],name=s['name'],sign=sign,rank=score,epoch=t0,period=p,hour=h,anchor2=a.t[int(aj)],cycles=int(nq),events=int(ne),k2=int(r2),k3=int(n3),opp3=int(rev),z=z,depth=dep,err=err,rp=rp,dom=dom,chi=chi,loo=loo,az1=sign*a.z[int(ai)],az2=sign*a.z[int(aj)],scale=a.scl))
                if len(candidate)==16:break
            allrows.extend(candidate)
    return allrows,stats
def search(tm,limit=18):
    t=roster()[1][tm];z=masked(tm,bundle(tm));st=dict(tm=tm,tic=t['tic'],nraw=int(t['nmeas']),nfiltered=len(z))
    rows=[];stats=[]
    if len(z)>30:
        l=light(z);b=basis(l);st.update(nbin=len(b.t),nights=len(b.first),tmin=min(b.t),tmax=max(b.t))
        rows,stats=runpass(tm,b,t,limit=limit)
    else:st.update(nbin=0,nights=0,tmin=0,tmax=0)
    st.update(ndip=sum(r['sign']==1 for r in rows),nbr=sum(r['sign']==-1 for r in rows),trials=sum(t['ntrials']for t in stats))
    return st,rows,stats
def save_result(tm):
    s,r,q=search(tm);out=dict(summary=s,rows=r,stats=q)
    put(M/'peaks'/(tm+'.json.gz'),gzip.compress((json.dumps(out,separators=(',',':'),allow_nan=False,default=lambda v:v.item())+'\n').encode(),mtime=0))
    return out
def collect():
    rows=[];stats=[];summary=[]
    for tm in order_stars():
        f=M/'peaks'/(tm+'.json.gz')
        if not f.exists():continue
        d=json.loads(gzip.decompress(f.read_bytes()));rows+=d['rows'];stats+=d['stats'];summary.append(d['summary'])
    if rows:write('derived/trials.csv.gz',rows)
    if stats:write('derived/diagnostics.csv.gz',stats)
    if summary:write('derived/summary.csv',summary)
    print('summary',len(summary),len(rows),sum(q['ntrials']for q in stats),flush=True)
    for sign in (1,-1):
        subset=[r for r in rows if r['sign']==sign and r['rp']<=2.5 and r['dom']<.68 and r['events']>=3]
        top=sorted(subset,key=lambda r:-r['rank']);seen=set()
        for s in top:
            if s['tm']in seen:continue
            seen.add(s['tm'])
            print(sign,s['tic'],s['name'],round(s['period'],5),round(s['hour'],2),round(s['rp'],2),round(s['z'],2),round(s['loo'],2),s['events'],s['k2'],s['k3'],s['opp3'],flush=True)
            if len(seen)>=8:break
def run(stop=None):
    count=0;started=time.time()
    for tm in order_stars():
        if (M/'peaks'/(tm+'.json.gz')).exists()or not cached(tm):continue
        d=save_result(tm);count+=1
        if count<=3 or count%10==0:print('processed',tm,count,d['summary']['trials'],round(time.time()-started,2),flush=True)
        if stop and count>=stop:break
    collect()
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else None)
