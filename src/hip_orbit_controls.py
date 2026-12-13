"""Compare moving-spectrum matches with control ephemerides using the real spectra.
The search grid is the same as hip_blends, rounded to the exact 2-pixel step for speed.
"""
from hip_blends import *
import ctypes as ct,os,subprocess
@lru_cache(None)
def core():
    src=Path(__file__).resolve().parent/'trails.cpp'
    dst=src.with_suffix('.so')
    if not dst.exists() or dst.stat().st_mtime<src.stat().st_mtime:
        tmp=src.with_suffix(f'.{os.getpid()}.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-ffast-math','-fPIC','-shared',str(src),'-o',str(tmp)],check=True)
        tmp.replace(dst)
    fun=ct.CDLL(str(dst)).trails
    fun.argtypes=[ct.c_int]*3+[ct.c_void_p]*5
    fun.restype=ct.c_int
    return fun
def search(c,G,w,sines):
    it=len(sines)
    w,c,sines=[np.ascontiguousarray(a,dtype='f8') for a in [w,c,sines]]
    n,ng=c.shape
    assert w.size==n and G.shape==(ng,ng) and sines.shape==(it,n)
    D=np.zeros((2*ng-1,ng))
    x,y=np.indices(G.shape)
    D[ng-1+y-x,x]=G
    sol=np.zeros((it,5))
    r=core()(n,ng,it,*[h.ctypes.data for h in (w,c,D,sines,sol)])
    if r!=0:raise RuntimeError(r)
    return sol
def run(label,num=512,seed=123706):
    t=time.monotonic()
    tab=np.load(BD/f'ccf_{label}.npz')
    c,G,w=[tab[j] for j in ['c','G','w']]
    rng=np.random.default_rng(seed)
    # Four kinds of probes. A full sweep in common phase at both P and 2P.
    # Random period within 25-60 d (uniform frequency) and shifted epoch.
    # Random permutations of the observed phases, two period hypotheses paired.
    n0=1+3*num
    per=np.r_[P,np.full(num,P),1./rng.uniform(1/60.,1/25.,num),np.full(num,P)]
    phase=np.r_[0.,(np.arange(num)+.5)*2./num,rng.uniform(0.,2.,num),np.zeros(num)]
    change=(TIME[None,:]-E)/per[:,None]-phase[:,None]
    for v in change[-num:]:rng.shuffle(v)
    v=np.vstack([np.sin(2*np.pi*change),np.sin(np.pi*change)])
    v=v/(2.*VPIX)
    est=search(c,G,w,v)
    a=pd.DataFrame(est,columns=['z','K','gamma','sigma','floor'])
    a.gamma*=2*VPIX
    a.sigma*=1.e6
    a['period']=np.tile(per,2)
    a['phase']=np.tile(phase,2)
    a['trial']=np.tile(np.arange(n0),2)
    a['test']=(['target']+['offset']*num+['period']*num+['shuffle']*num)*2
    a['multiple']=np.repeat([1,2],n0)
    for i in (0,n0):
        x=a.iloc[i]
        z=track(x.gamma,x.K,x.multiple)[None,:]
        numerator=contributions(c,z,w).sum()
        norm=design_power(G,z,w)[0]**.5
        assert abs(numerator/norm-x.z)<1.e-6,(numerator/norm,x.z)
    a.to_parquet(BD/f'control_{label}.parquet',index=False)
    print(label,'n',num,'seconds',round(time.monotonic()-t,2),'actual',est[[0,n0],0].round(3),
          *(np.round(a[a.test==k].groupby('trial').z.max().quantile([.5,.95]).values,2) for k in ['offset','period','shuffle']),flush=True)
def collect():
    tab=[]
    for p in sorted(BD.glob('control_*.parquet')):
        q=pd.read_parquet(p);q['proxy']=p.stem.split('_')[-1];tab.append(q)
    a=pd.concat(tab,ignore_index=True)
    rows=[]
    for proxy,x in list(a.groupby('proxy'))+[('all',a)]:
        for mult,y in [(0,x),(1,x[x.multiple==1]),(2,x[x.multiple==2])]:
            for tag in ['period','offset','shuffle']:
                actual=y[y.test=='target'].z.max()
                u=y[y.test==tag].groupby('trial').z.max()
                rows.append(dict(proxy=proxy,F=mult,control=tag,z=actual,beat=(u>=actual).sum(),n=len(u),maximum=u.max(),q95=u.quantile(.95),median=u.median()))
    r=pd.DataFrame(rows)
    r.to_csv(DV/'spectra_ephemeris_controls.csv',index=False)
    print(r[r.proxy=='all'].round(4).to_string(index=False))
if __name__=='__main__':
    num=int(sys.argv[1])
    for p in sys.argv[2:]:run(p,num)
    collect()

