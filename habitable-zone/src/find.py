"""Sign-symmetric transit search on whole discovery sectors only."""
from pathlib import Path
from functools import lru_cache
from get_lc import *
import subprocess,ctypes as ct
from scipy.ndimage import uniform_filter1d,maximum_filter1d
from scipy.signal import find_peaks
from collections import defaultdict
DT=1/360
KE=('score P T D z drop chi depth nev n2 n3 sectors maxz minz parity full eff mincov k').split()
SRC=Path(__file__).resolve().parent
@lru_cache(None)
def kernel():
    p=SRC/'sequences.so';s=SRC/'sequences.cpp'
    if not p.exists() or s.stat().st_mtime>p.stat().st_mtime:
        tmp=p.with_suffix('.'+str(os.getpid())+'.so')
        subprocess.run([os.environ.get('CXX','c++'),'-Wall','-O3','-fPIC','-std=c++17','-shared',str(s),'-o',str(tmp)],check=True)
        tmp.replace(p)
    k=ct.CDLL(str(p)).scan
    v,i,d=ct.c_void_p,ct.c_int,ct.c_double
    k.argtypes=[v,i,v,i,d,d,d,d,d,i,v];k.restype=i
    return k
def mad(x):return 1.4826022185*np.median(np.abs(x-np.median(x)))
def delta(t,p,t0):return (t-t0)-p*np.rint((t-t0)/p)
def grid(data,which='pdc',inject=None,mask=()):
    parts=[]
    for m,t,f,s,n in data:
        if len(t)<240:continue
        y=s if which=='sap' else f
        y=(y/np.median(y)-1.)*1e6
        if inject:
            p,t0,d,amp=inject
            y=y-amp*np.clip((.5-np.abs(delta(t,p,t0))/d)/.15,0.,1.)
        for p,t0,dh in mask:
            n=np.where(np.abs(delta(t,p,t0))<dh/24*.75,0.,n)
        # Split each 8-min point over two 4-min bins. Coherent masking of both signs.
        good=(np.diff(t)<.0065)&(n[1:]>0)&(n[:-1]>0)
        if good.sum()<150:continue
        sd=max(10.,mad(np.diff(y)[good])*.70710678)
        at=np.rint(t/DT-.5).astype(int)
        start=at.min()
        ix=at-start
        if ix.max()>36000:continue
        w=np.bincount(ix,weights=n*.125)
        yy=np.bincount(ix,weights=y*n*.125)
        w=np.r_[w,0]+np.r_[0,w]
        yy=np.r_[yy,0]+np.r_[0,yy]
        j=np.arange(len(w));g=(j+start)*DT
        # Clip isolated impulses and the peaks of very deep transients.
        # Deep structures still remain evident in the unaltered native data.
        b=uniform_filter1d(w,119,mode='constant')
        bg=uniform_filter1d(yy,119,mode='constant')/np.maximum(.075,b)
        r=yy-bg*w
        yy=bg*w+np.clip(r,-7.*sd*w,7.*sd*w)
        parts.append((int(m['SECTOR']),g,w,yy,sd))
    return parts
def boxes(parts,d):
    # Full and side intervals. Use windows with sufficient exposure on both sides
    # for a local offset and an approximate slope. Propagate actual sample counts.
    u=(round(d*.65)*2+1);v=round(d*2.22)*2+1
    stack=[]
    for sec,g,w,y,sd in parts:
        def roll(a,len0):return uniform_filter1d(a,len0,mode='constant')*len0
        def sides(a):
            k=(v-u)//2;o=(u+1)//2;z=np.cumsum(np.pad(a,(0,0)))
            l=np.zeros_like(a); r=l.copy()
            l[o:]=z[:-o];l[o+k:]-=z[:-(o+k)]
            r[:-(o+k-1)]=z[o+k-1:]
            r[-(o+k-1):]=z[-1]
            r[:-(o-1)]-=z[o-1:];r[-(o-1):]=0.
            return l,r
        wl,wr=sides(w)
        wc=roll(w,d)
        ok=(wc>=d*.195)&(wl>=(v-u)*.115)&(wr>=(v-u)*.115)
        if ok.sum()<75:continue
        yl,yr=sides(y)
        dep=.5*(yl[ok]/wl[ok]+yr[ok]/wr[ok])-roll(y,d)[ok]/wc[ok]
        dep-=np.median(dep)
        sig=np.sqrt(1/wc[ok]+.25/wl[ok]+.25/wr[ok])
        isigma=1/(sig*max(.92*sd,mad(dep/sig)))
        A=np.column_stack((g[ok],dep*isigma,isigma,np.clip(wc[ok]*2/d,0.,1.),np.full(ok.sum(),sec)))
        stack.append(A)
    return np.vstack(stack) if stack else np.empty((0,5))
def scan(A,d,pmin,pmax,sign,nsmax=80):
    if len(A)<100:return np.empty((0,len(KE)))
    z=A[:,1]*sign
    ix=find_peaks(z,distance=max(2,int(.72*d)),height=2.62)[0]
    if len(ix)>nsmax:ix=np.sort(ix[np.argsort(z[ix])[-nsmax:]])
    if len(ix)<2:return np.empty((0,len(KE)))
    ix=np.ascontiguousarray(ix,'i4')
    x=np.empty((len(ix)*len(ix)*2,len(KE)),'d')
    nr=kernel()(A.ctypes.data,len(A),ix.ctypes.data,len(ix),pmin,pmax,sign,DT,d*DT,len(x),x.ctypes.data)
    if nr<0:raise ValueError('scan '+str(nr))
    return x[:nr]
def thin(x,n):
    if not len(x):return []
    # Keep independent aliases with distinct period or time, suppress nearby grid repeats.
    ix=np.argsort(-x[:,0])
    top=[]
    for j in ix[:400]:
        r=x[j]
        if any(abs(r[1]-y[1])<.003*r[1] and abs(delta(y[2],r[1],r[2]))<r[3]*.68 for y in top):continue
        top.append(r)
        if len(top)>=n:break
    return top
def search(r,parts,nmax=8,nsmax=80):
    if not parts:return pd.DataFrame()
    tab=[]
    widths=sorted(set(max(5,round((frac*r.td/24/DT-1)*.5)*2+1) for frac in [.43,.61,.82,1.04,1.31,1.66]))
    for d in widths:
        D=d*DT
        A=boxes(parts,d)
        # Period-specific duration bounds. Intentionally broad for eccentricity and grazing.
        lo=max(r.hzmin,r.prg*(D*24/r.td/1.40)**3)
        hi=min(r.hzmax,r.prg*(D*24/r.td/.35)**3)
        if hi<lo:continue
        for sign in (1,-1):
            x=scan(A,d,lo,hi,sign,nsmax=nsmax)
            if not len(x):continue
            for group in [x[x[:,8]==2],x[x[:,8]>=3]]:
                for rec in thin(group,nmax*2):tab.append([sign]+list(rec))
    if not len(tab):return pd.DataFrame()
    a=np.asarray(tab)
    rows=[]
    for sign in (1,-1):
        w=a[a[:,0]==sign,1:]
        for typ,sub in [('multi',w[w[:,8]>=3]),('two',w[w[:,8]==2])]:
            for i,y in enumerate(thin(sub,nmax)):
                rows.append([int(r.tic),sign,typ,i+1]+list(y))
    df=pd.DataFrame(rows,columns=['tic','sign','kind','rank']+KE)
    df['rp']=np.sqrt(df.depth*1e-6)*109.076*r.rad
    df['dr']=df.D*24/(r.td*(df.P/r.prg)**(1/3))
    df['flux']=r.lum/((df.P/365.256)**(4/3)*r.mass**(2/3))
    return df
def show(df,n=2):
    if not len(df):print('no signal');return
    print(df[(df['rank']<=n)].drop(columns=['full','eff','mincov','k','rank']).round(4).to_string(index=False),flush=True)
def stars():return pd.read_csv(OUT/'stars.csv',dtype={'reserve':str}).fillna({'reserve':''})
def test():
    x=stars();kernel()
    for r in x.iloc[:12].itertuples():
        if not path(r.tic).exists():continue
        t0=time.monotonic()
        parts=grid(unpack(r.tic));a=search(r,parts)
        print(r.tic,r.group,round(time.monotonic()-t0,3),len(parts),round(r.td,2))
        show(a,1)
if __name__=='__main__':test()
