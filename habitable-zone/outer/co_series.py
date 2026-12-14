"""TIC 332477926 discovery-only time series and projected transit-depth profiles."""
from tt_curves import *
from tt_chop import best
import ctypes,subprocess,functools
O=Path('co');TIC='332477926'
MIN=1440.;BIN=20.
@functools.lru_cache(None)
def sine():
    r,x=best();q=next(z for z in read(V/'fits.csv')if z['id']=='TT088')
    return float(q['epoch_bjd'])-2457000.+x[0]/MIN,float(q['period'])+x[1]/(60.*MIN),x[2],x[3],x[4]/120.
def wave(t):
    t0,p,A,B,f=sine();a=2.*math.pi*f*(t-t0)/p
    return A*np.sin(a)+B*np.cos(a)
def source():
    checks={(q['tic'],q['sector']):q for q in gzrows(V/'all.csv.gz')}
    data=[]
    for r in verify(CODE):
        if r['tic']!=TIC:continue
        q=checks[TIC,r['sector']]
        a=known(r)
        if a is None:a=read_cache(r)[1]
        assert array_hash(a)==q['array_sha256']
        t,p,s=a
        data.append((int(r['sector']),t,p.astype(float),s.astype(float),float(r['crowd'])))
    assert len(data)==40
    return data
def corrected(raw,mask=145.,inject=None):
    pieces=[];t0,p,A,B,f=sine()
    for sec,t,v,s,crowd in raw:
        k=np.rint((t-t0)/p);w=t0+k*p+wave(t0+k*p)/MIN
        use=np.isfinite(v+s)&(s>0.)&(v>0.)&(abs(t-w)*MIN>mask)
        y=(v/np.median(v[use])-1.)*1.e6;sa=(s/np.median(s[use])-1.)*1.e6/np.clip(crowd,.1,1.)
        if inject is not None:
            ep,P,sc,W,sign=inject
            z=abs(((t-sc*wave(t)/MIN-ep+.5*P)%P-.5*P)*MIN)
            d=sign*np.clip(.5+(.5*W-z)/25.,0.,1.);y-=d;sa-=d
        idx=np.flatnonzero(use);test=np.diff(t[idx])<2.13/MIN
        sp=max(1.,robust(np.diff(y[idx])[test])/math.sqrt(2.));ss=max(1.,robust(np.diff(sa[idx])[test])/math.sqrt(2.))
        for q,sigma in [(y,sp),(sa,ss)]:
            z=q[idx];med=np.median(np.stack([np.roll(z,j)for j in [-3,-2,-1,0,1,2,3]]),axis=0)
            bad=abs(z-med)>6.5*sigma;bad[:3]=False;bad[-3:]=False;use[idx[bad]]=False
        tt=t[use];u=y[use];r=sa[use]
        seg=(tt[0],tt[-1])
        pieces.append(NS(sec=sec,t=tt,y=u,s=r,sp=sp,ss=ss,limits=seg))
    return pieces
def project_grid(b,centers,width,field='y',form=1):
    t=(b.t-b.t[0])*MIN/width;u=(centers-b.t[0])*MIN/width
    y=getattr(b,field);sig=b.sp if field=='y'else b.ss
    # Exact FWL projection of local box depth on affine baselines. Wings are
    # separated from contacts. Equal day scale across both flux signs.
    ix=[np.searchsorted(t,u+j)for j in (-1.62,-.65,-.5,.5,.65,1.62)]
    l,m,a,c,d,e=ix
    def moments(x):
        g=np.r_[0.,np.cumsum(x)]
        return g[c]-g[a],g[m]-g[l]+g[e]-g[d]
    n1=c-a;n0=m-l+e-d
    t1,t2=moments(t);r1,r2=moments(t*t);z1,z2=moments(y);u1,u2=moments(y*t)
    mu=(t1+t2)/np.maximum(1,n1+n0);rz=r1+r2-mu*(t1+t2)
    proj=(t1-n1*mu)/np.maximum(rz,1.e-15)
    w=n1-n1*n1/np.maximum(n0+n1,1)-proj*(t1-n1*mu)
    v=-(z1-n1*(z1+z2)/np.maximum(n1+n0,1)-proj*(u1+u2-mu*(z1+z2)))
    good=(m-l>=.26*width)&(e-d>=.26*width)&(n1>=.32*width)&(w>.12*width)
    scale=max(1.,robust(v[good]/np.sqrt(w[good]))/sig)if sum(good)>20 else 1.
    den=(sig*scale)**2
    out=np.column_stack([np.where(good,v/den,0.),np.where(good,w/den,0.)])
    return out,scale
def tables(pieces,width,scale,step=BIN):
    lo=min(b.t[0]for b in pieces)-.7;hi=max(b.t[-1]for b in pieces)+.7
    axis=lo+np.arange(int((hi-lo)*MIN/step)+1)*step/MIN
    actual=axis+scale*wave(axis)/MIN
    actual=axis+scale*wave(actual)/MIN
    mat=np.zeros((len(axis),2),dtype=np.float32)
    for b in pieces:
        i,j=np.searchsorted(actual,[b.t[0],b.t[-1]])
        tab,s=project_grid(b,actual[i:j],width);segment=mat[i:j]
        prefer=tab[:,1]>segment[:,1];segment[prefer]=tab[prefer]
    return axis,mat
@functools.lru_cache(None)
def library():
    d=(O/'sweep.so');compiler=(O/'cc').resolve();compiler.mkdir(exist_ok=True)
    src=Path('co_sweep.cpp')
    if not d.exists()or src.stat().st_mtime>d.stat().st_mtime:
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-shared','-fPIC',str(src),'-o',str(d)],check=True,env=dict(os.environ,TMPDIR=str(compiler),CLANG_MODULE_CACHE_PATH=str(compiler)))
    fun=ctypes.CDLL(str(d.resolve())).spectrum
    vec=lambda k:np.ctypeslib.ndpointer(k,flags='C_CONTIGUOUS')
    fun.argtypes=[ctypes.c_int,vec(np.float32),ctypes.c_int,vec(np.float64),ctypes.c_int,vec(np.float64)];fun.restype=ctypes.c_longlong
    return fun
