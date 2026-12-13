"""Longer-period cross-check independent of the global flattening used for discovery.
Search times are indices into a dense 8-minute grid, with zero weights in data gaps.
This is an exploration, not an occurrence-rate or false-alarm calibration.
"""
from prepare import *
from scipy.ndimage import maximum_filter1d
import ctypes as ct,os,subprocess,time,sys
from pathlib import Path
from functools import lru_cache
HERE=Path(__file__).resolve().parent
SPARSE=R/'sparse'
SPARSE.mkdir(exist_ok=True)
DUR=np.array([1.4,2.1,3.1,4.65,6.7,9.5,13.])
BINS=180
NAMES='i j k P z drop chi rank n n3 nsec3 clear peak weak depth n4 n5'.split()
@lru_cache(None)
def kernel():
    src=HERE/'sparsegrid.cpp';lib=src.with_name('sparsegrid_c.so')
    if not lib.is_file() or lib.stat().st_mtime<src.stat().st_mtime:
        tmp=src.with_suffix(f'.{os.getpid()}.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-fPIC','-shared',str(src),'-o',str(tmp)],check=True)
        tmp.replace(lib)
    k=ct.CDLL(str(lib)).sparse
    k.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_double,ct.c_double,ct.c_double,ct.c_int,ct.c_int,ct.c_void_p]
    k.restype=ct.c_int
    return k
def samples(tic,tau,mask=True):
    v=signals(tic)
    sectors=[]
    for f in sorted((CURVE/str(tic)).glob('*.npz')):
        sec=int(f.stem)
        with np.load(f) as h:
            t=h['TIME'].astype('d')
            y=h['PDCSAP_FLUX'].astype('d')
            u=h['QUALITY']
        m=(u==0)&np.isfinite(y+t)&(y>0.)
        if mask:
            for r in v.itertuples():m&=~shape_k(t,r,tau,ratio=1.65)
        if m.sum()<800:continue
        tt=t[m];z=y[m]/np.median(y[m])-1.
        scatter=mad(np.diff(z))/np.sqrt(2.)
        if not 2.e-6<scatter<.2:continue
        # Only reject isolated, extreme single-sample deviations.
        med=.5*(np.roll(z,1)+np.roll(z,-1))
        good=(abs(z-med)<8.*scatter)|(abs(np.roll(z,1)-np.roll(z,-1))>4.*scatter)
        if good.sum()<700:continue
        tt=tt[good];z=z[good]
        mid=tt.mean()
        x=tt-mid
        cs=np.zeros((len(tt)+1,5))
        cs[1:]=np.cumsum(np.c_[np.ones(len(x)),x,x*x,z,z*x],axis=0)
        idx=np.arange(int(tt[0]*BINS)-1,int(tt[-1]*BINS)+2,dtype='i4')
        sectors.append((sec,tt,idx,cs,scatter))
    return sectors
def score_one(t,index,sums,noise,duration):
    d=duration/24.
    # The central 90% of a duration is in the box. The immediately adjacent
    # 18% on each side is withheld to allow for finite ingress and curvature.
    p=index/BINS
    lo,ol,l,r,oh,hi=np.searchsorted(t,p[None,:]+d*np.array([-1.65,-.63,-.45,.45,.63,1.65])[:,None])
    sw=sums[r]-sums[l]
    side=(sums[ol]-sums[lo])+(sums[hi]-sums[oh])
    n,u,v,y,z=(side+sw).T
    b,x,_,f,_=sw.T
    expect=720.*d
    good=(b>=.31*expect)&((n-b)>=.58*expect)
    with np.errstate(invalid='ignore',divide='ignore'):
        xx=v-u*u/n
        bx=x-b*u/n
        info=b-b*b/n-bx*bx/xx
        signal=-f+b*y/n+bx*(z-y*u/n)/xx
        formal=signal/np.sqrt(info)/noise
    good&=(info>.042*expect)&np.isfinite(formal)
    ok=(ol-lo>.18*expect)&(hi-oh>.18*expect)
    if good.sum()<5 or not np.any(good):return
    norm=max(1.,mad(formal[good]))
    z=formal[good]/norm
    w=np.sqrt(info[good])/noise/norm
    return index[good],z,w,ok[good],norm
def maps(sectors,d):
    n=1+sectors[-1][2][-1]-sectors[0][2][0]
    offset=sectors[0][2][0]
    X=np.zeros((n,4));f=[]
    for sec,tt,index,cs,sigma in sectors:
        a=score_one(tt,index,cs,sigma,d)
        if not a:continue
        ids,z,w,ok,norm=a
        X[ids-offset]=np.column_stack([z,w,ok,np.full(len(z),sec)])
        f.append(dict(sec=sec,sig=sigma,n=len(tt),test=len(ids),duration=d,scale=norm,
            nclear=ok.sum(),high=z.max(),low=z.min()))
    return X,offset,f
def matches(X,offset,d,tau,sign=1,mintr=3,maximum=54):
    pmin=max(12.,(d/24./(1.6*tau))**3)
    pmax=min(240.,(d/24./(.32*tau))**3)
    if pmin>pmax:return
    length=max(2,int(np.ceil(.86*d*BINS/24.)))
    z=sign*X[:,0]
    p=np.flatnonzero((z>3.)&(z>=maximum_filter1d(z,2*length+1)))
    if len(p)<2:return
    # Limit the number of seeds contributed by any one observing sector.
    ids=[];counts={}
    for j in p[np.argsort(z[p])[::-1]]:
        sec=int(X[j,3]);n=counts.get(sec,0)
        if n>=15:continue
        ids.append(j);counts[sec]=n+1
        if len(ids)>=maximum:break
    ix=np.array(sorted(ids),dtype='i4')
    cap=(len(ix)*(len(ix)-1))//2
    if not cap:return
    y=np.zeros((cap,len(NAMES)))
    k=kernel()(X.ctypes.data,len(X),ix.ctypes.data,len(ix),pmin*BINS,pmax*BINS,float(sign),mintr,cap,y.ctypes.data)
    assert k>=0
    if k==0:return
    a=pd.DataFrame(y[:k],columns=NAMES)
    a['period']=a.P/BINS;a['epoch']=(a.i+offset)/BINS;a['tend']=(a.j+offset)/BINS
    a['sign']=sign;a['mintr']=mintr;a['duration']=d;a['seeds']=len(ix);a['matches']=len(a)
    a['dr']=d/24./(tau*np.cbrt(a.period))
    a['ppm']=a.depth*1.e6
    return a.nlargest(30,'rank').drop(columns=['depth','i','j','P'])
def run(star,output=SPARSE,mask=True,verbose=False):
    tic=int(star.tic)
    tau=tau_(star)
    out=output/(str(tic)+'.csv')
    if out.exists() and not verbose:return
    x=samples(tic,tau,mask)
    if len(x)<2:return
    results=[];census=[]
    t=time.monotonic()
    for d in DUR:
        if d/24.>1.6*tau*np.cbrt(240.) or d/24.<.32*tau*np.cbrt(12.):continue
        m,o,stats=maps(x,d);census+=stats
        for sign in [1,-1]:
            for mintr in [3,2]:
                a=matches(m,o,d,tau,sign,mintr)
                if a is not None:results.append(a)
    if len(results):
        a=pd.concat(results,ignore_index=True)
        a=a.sort_values('rank',ascending=False)
        a['tic']=tic
        a['nsec']=len(x)
        best=a.groupby(['sign','mintr'],as_index=False,sort=False).head(72)
        if verbose:print(best.drop_duplicates(['sign','mintr','duration']).head(14)[['sign','mintr','period','epoch','duration','z','drop','chi','rank','n','n3','nsec3','clear','peak','weak','ppm']].round(4).to_string(index=False))
    else:
        best=pd.DataFrame(dict(tic=[tic],sign=[0],rank=[np.nan],nsec=[len(x)],period=[np.nan]))
    if not verbose:
        tmp=out.with_suffix('.temp')
        best.to_csv(tmp,index=False,float_format='%.10g')
        tmp.replace(out)
        df=pd.DataFrame(census)
        df.to_csv(out.with_suffix('.summary'),index=False,float_format='%.7g')
    return best
def tau_(star):return tau(star.rad,star.mass)
def inspect(tic,duration,period,epoch,sign=1):
    q=pd.read_csv(R/'transit_hosts.csv');star=q[q.tic==tic].iloc[0]
    x=samples(tic,tau_(star));m,o,stats=maps(x,duration)
    out=[]
    for k in range(int(np.floor((o/BINS-epoch)/period)),int(np.ceil(((o+len(m))/BINS-epoch)/period)+1)):
        t=epoch+k*period;i=round(t*BINS-o)
        if not(0<=i<len(m)) or m[i,1]<=0:continue
        z,w,edge,sec=m[i]
        out.append(dict(tic=tic,k=k,t=t,sec=int(sec),z=z*sign,ppm=z*sign/w*1.e6,err=1.e6/w,twoside=int(edge)))
    return pd.DataFrame(out)
def batch(start=0,stop=730):
    tab=pd.read_csv(R/'transit_hosts.csv')
    begin=time.monotonic();count=0
    for star in tab.iloc[start:stop].itertuples():
        q=run(star)
        if q is None:continue
        count+=1
        if len(q)>1:
            v=q[q.mintr==3].head(1)
            if len(v) and v['rank'].iloc[0]>8.:
                r=v.iloc[0]
                print('peak',int(star.tic),int(r.sign),round(r.period,5),round(r.z,2),round(r['rank'],2),r.n,r.nsec3,flush=True)
        if count%10==0:print('processed',count,'s',round(time.monotonic()-begin,2),flush=True)
    print('done',count,'s',round(time.monotonic()-begin,2),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='batch':
        batch(*map(int,sys.argv[2:]))
    else:
        tab=pd.read_csv(R/'transit_hosts.csv')
        for tic in sys.argv[1:]:
            r=tab[tab.tic==int(tic)].iloc[0]
            print('test',tic,r.hostname,r.n)
            run(r,verbose=True)

