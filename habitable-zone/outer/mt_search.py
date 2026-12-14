"""Full-cadence exploratory TESS transit search at both photometric signs.
Only the allocated two-minute observations can be loaded. Time is BJD TDB
minus 2457000 in C++ and restored to full days in the public peak records.
"""
from mt_fetch import *
import ctypes as ct,subprocess
from scipy.ndimage import maximum_filter1d,gaussian_filter1d
from functools import lru_cache
ALLOC='58d496756da17767c85e96282f55b0b54c59a9a4eab7e01ee32f8af3844febf5'
CAL=['92226327','410153553','67646988']
HOURS=np.array([.31,.39,.49,.62,.78,.98,1.24,1.56,1.97,2.48,3.12,3.94,4.96,6.25])
COLS='period epoch z loo red_chi rating n sectors n2 n3 worst best depth coverage nfull sectors2 edge first last'.split()
@lru_cache(None)
def info():
    _,rows=verify(ALLOC)
    stars={v['tic']:v for v in readcsv(MT/'stars.csv')};files=defaultdict(list)
    for r in rows:
        if r['role']in ['discovery','calibration']:files[r['tic']].append(r)
    controls=[x for x in getcsv('derived/forecast.csv')if x['role']=='retrospective']
    for t in CAL:
        r=next(x for x in getcsv('planets.csv')if x['tic']==t)
        stars[t]=dict(tic=t,tm=r['tm'],name=r['pl_name'].rsplit(' ',1)[0],pin='2.5',pout='42.',mass=r['st_mass'],rad=r['st_rad'],teff=r['st_teff'],field=t)
    known=defaultdict(list)
    for q in getcsv('known_mask.csv'):
        if q['tic']in CAL:continue
        known[q['tic']].append(('TOI '+q['label'],float(q['period']),float(q['epoch']),float(q['duration'])))
    for r in getcsv('derived/tces.csv'):
        if r['tic']in CAL:continue
        # Suppress strong short-period variables. We separately veto public
        # aliases post-search, irrespective of their reported signal strength.
        p,h=float(r['period']),float(r['duration'])
        if p<2.5 or float(r['model_snr'] or 0.)>=12.:
            known[r['tic']].append((r['tceid'],p,2457000.+float(r['time0bt']),min(h,p*24.*.09)))
    return stars,files,known,controls
@lru_cache(None)
def kernel():
    src=Path('transit_kernel.cpp');p=MT/'build';p.mkdir(exist_ok=True)
    lib=p/'mt.so';env=dict(os.environ,TMPDIR=str(p.resolve()),CLANG_MODULE_CACHE_PATH=str(p.resolve()))
    if not lib.exists()or lib.stat().st_mtime_ns<src.stat().st_mtime_ns:
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-shared','-fPIC',str(src),'-o',str(lib)],env=env,check=True)
    f=ct.CDLL(str(lib.resolve()));i=ct.c_int;d=ct.c_double;v=ct.c_void_p
    for n,args,rt in [('intervals',[i,v],i),('maps',[v,v,i,d,d,i,i,i,i,i,v,d,d],d),('search',[v,i,i,i,v,i,d,d,d,d,v,i],i),('refine',[v,i,i,i,v,i,d,i,d,v],i)]:
        fn=getattr(f,n);fn.argtypes=args;fn.restype=rt
    return f
def detrend(t,y,sig,scale):
    step=1./144.;q=(t-t[0])/step;k=np.rint(q).astype(int);n=max(k)+1;x=np.arange(n)
    width=max(5.,1.55*scale/step);weights=np.ones(len(t))
    def smooth(v):return gaussian_filter1d(np.bincount(k,weights=v,minlength=n),width,mode='constant',truncate=3.5)
    for it in range(3):
        w=smooth(weights);u=smooth(weights*q);a=smooth(weights*q*q)
        y0=smooth(weights*y);y1=smooth(weights*q*y);det=w*a-u*u
        linear=(y0*(a-u*x)+y1*(w*x-u))/np.maximum(det,1.e-8)
        mu=np.where(det>1.e-7,linear,y0/np.maximum(w,1.e-10))
        e=y-np.interp(q,x,mu)
        if it<2:weights=1./(1.+(e/max(3.*sig,3.*mad(e)))**4)
    return e
def prep(tic,scale=None,raw=False):
    stars,files,blocks,controls=info();star=stars[tic]
    tau=.07563*float(star['rad'])*float(star['mass'])**(-1./3.)
    lo,hi=float(star['pin']),float(star['pout']);out={}
    if scale is None:scale=tau*(lo*hi)**(1./6.)
    for r in files[tic]:
        doc,(t,fl,sa)=unpack(r)
        i=int(r['sector']);y=(sa if raw else fl)
        keep=np.ones(len(t),bool)
        for label,p,e,h in blocks[tic]:
            keep&=abs(phase(t,e,p/2.))>.8*h/24.
        if tic=='92226327':
            obs=next(x for x in controls if x['obj']=='LHS 1140 c')
            keep&=abs(phase(t,float(obs['epoch_bjd']),float(obs['period'])))>1.2*float(obs['hour'])/24.
        if keep.sum()<300:continue
        tt=t[keep]-2457000.;yy=1.e6*(y[keep]/np.median(y[keep])-1.)
        if raw:yy/=min(1.,max(.25,float(doc.get('crowd')or 1.)))
        good=abs(yy)<max(85000.,20.*mad(yy));tt=tt[good];yy=yy[good]
        if len(tt)<300:continue
        adj=np.diff(tt)<1.8/720.
        sig=max(50.,mad(np.diff(yy)[adj])/np.sqrt(2.)if adj.sum()>60 else mad(yy))
        if scale>0.:yy=detrend(tt,yy,sig,scale)
        out[i]=(np.ascontiguousarray(tt),np.ascontiguousarray(yy),1./720.,sig)
    return out
def width_search(seq,tic,h):
    star=info()[0][tic];radius=float(star['rad'])
    tau=.07563*radius*float(star['mass'])**(-1./3.)
    d=h/24.;pl=max(float(star['pin']),(d/(tau*1.28))**3);ph=min(float(star['pout']),(d/(tau*.36))**3)
    if not seq or ph<=pl:return [],[]
    f=kernel();bins=720 if h<.64 else 480 if h<1.1 else 360 if h<2.5 else 240
    start=int(min(v[0][0]for v in seq.values())*bins)-3;end=int(max(v[0][-1]for v in seq.values())*bins)+3
    X=np.zeros((end-start+1,4),dtype='f4');intervals=[];anchors={1:[],-1:[]}
    half=int(math.ceil(.78*d*bins))
    for sector,(t,y,cad,sig)in sorted(seq.items()):
        first=math.ceil(t[0]*bins);last=int(t[-1]*bins)
        var=f.maps(t.ctypes.data,y.ctypes.data,len(t),d,cad,sector,first,last,start,bins,X.ctypes.data,sig,2.30)
        if var<=0.:continue
        intervals.append((first-start,last-start))
        for sign in [1,-1]:
            z=sign*X[first-start:last-start+1,0]
            ix=np.flatnonzero((z>1.9)&(maximum_filter1d(z,2*half+1)==z))
            if len(ix):
                u=ix[np.argsort(-z[ix],kind='stable')[:25]]
                anchors[sign].extend((u+first-start).tolist())
    if not intervals:return [],[]
    slots=np.array(sorted(intervals),dtype='i4')
    if f.intervals(len(slots),slots.ctypes.data):raise ValueError('intervals')
    depthmax=(2.9/(109.076*radius))**2*1.e6
    rows=[];stats=[]
    for sign,q in anchors.items():
        if len(q)<2:continue
        u=np.array(q,dtype='i4')
        u=np.sort(u[np.argsort(-sign*X[u,0],kind='stable')[:82]])
        out=np.empty((len(u)*(len(u)-1),len(COLS)))
        n=f.search(X.ctypes.data,len(X),start,bins,u.ctypes.data,len(u),pl,ph,sign,depthmax,out.ctypes.data,len(out))
        assert n>=0
        stats.append(dict(tic=tic,h=h,sign=sign,sectors=len(slots),lo=pl,hi=ph,anchors=len(u),ranked=n))
        if n<1:continue
        candidates=out[:n];ix=[]
        for cond,lim in ((candidates[:,6]>=3,85),(candidates[:,6]==2,47)):
            ids=np.flatnonzero(cond);ix.extend(ids[np.argsort(-candidates[ids,5],kind='stable')[:lim]])
        a=np.ascontiguousarray(candidates[ix]);b=np.empty_like(a)
        f.refine(X.ctypes.data,len(X),start,bins,a.ctypes.data,len(a),sign,max(2,int(round(.17*d*bins))),depthmax,b.ctypes.data)
        for v in b:
            if v[5]<3.8 or not float(star['pin'])<=v[0]<=float(star['pout']):continue
            z=dict(zip(COLS,v.tolist()))
            for k in ('epoch','first','last'):z[k]+=2457000.
            rows.append(dict(tic=tic,field=star['field'],sign=sign,hour=h,r_proxy=109.076*radius*math.sqrt(v[12]*1.e-6),**z))
    return rows,stats
def search(tic):
    seq=prep(tic);rows=[];stats=[]
    for h in HOURS:
        v,s=width_search(seq,tic,h);rows+=v;stats+=s
    seen=defaultdict(list);retained=[]
    for x in sorted(rows,key=lambda x:-x['rating']):
        pair=x['n']==2;g=seen[x['sign'],pair]
        if len(g)>=(22 if pair else 38):continue
        def same(q):
            dt=.47*max(x['hour'],q['hour'])/24.
            if pair:return abs(x['first']-q['first'])<dt and abs(x['last']-q['last'])<dt
            return abs(x['period']/q['period']-1.)<.01 and max(abs(phase(x['first'],q['epoch'],q['period'])),abs(phase(x['last'],q['epoch'],q['period'])))<dt
        if any(same(q)for q in g):continue
        g.append(x);retained.append(x)
    return dict(tic=tic,nobs=int(sum(len(x[0])for x in seq.values())),nsec=len(seq),peaks=retained,stats=stats)
def run():
    stars,files,blocks,controls=info();order=['92226327']+[t for t,x in stars.items()if t not in CAL]
    rows=[];stats=[];summ=[]
    for j,t in enumerate(order):
        if not all(location(r).exists()for r in files[t]):continue
        f=MT/'peaks'/(t+'.json.gz');free()
        if f.exists():item=json.loads(gzip.decompress(f.read_bytes()))
        else:
            item=search(t);put(f,gzip.compress((json.dumps(item,separators=(',',':'),allow_nan=False)+'\n').encode(),mtime=0))
        rows+=item['peaks'];stats+=item['stats'];summ.append(dict(tic=t,nobs=item['nobs'],nsec=item['nsec'],retained=len(item['peaks'])))
        top=[next((q for q in item['peaks']if q['sign']==s),None)for s in [1,-1]]
        print(j,t,stars[t]['name'],item['nsec'],[(round(v['period'],6),round(v['z'],2),round(v['rating'],2),int(v['n']))if v else None for v in top],flush=True)
    if rows:dump('peaks.csv.gz',rows);dump('stats.csv.gz',stats);dump('summary.csv',summ)
    print('final',len(summ),len(rows),Counter(v['sign']for v in rows),flush=True)
if __name__=='__main__':run()
