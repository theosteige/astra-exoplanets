"""Assess a gravity signature on b and c without Gaussianizing transit times.
These approximate likelihoods use fixed local noise scales and linear baselines,
and a common discrete shape per signal. No planet identification by timing alone.
"""
from hip_ttv_trials import *
from functools import lru_cache
from scipy.ndimage import gaussian_filter1d
from scipy.special import logsumexp
import ctypes as ct,os,subprocess
from hip_timing import target_segments,likelihood,shape_grid
HERE=Path(__file__).resolve().parent
J=DEST/'time_marginal'
J.mkdir(exist_ok=True)
@lru_cache(None)
def kernel():
    lib=HERE/'ttvlike.so';src=HERE/'ttvlike.cpp'
    if not lib.exists() or lib.stat().st_mtime<src.stat().st_mtime:
        tmp=lib.with_suffix(f'.{os.getpid()}.so')
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-fPIC','-shared',str(src),'-o',str(tmp)],check=True)
        tmp.replace(lib)
    k=ct.CDLL(str(lib)).ttvlike
    k.argtypes=[ct.c_int]*5+[ct.c_void_p]*6+[ct.c_int]
    k.restype=ct.c_int
    return k
def arr(x):return np.ascontiguousarray(x,dtype='d')
def wider(k,mode):
    f=J/f'grid_{k}_{mode}.npz'
    if not f.exists():
        a,z=get(k,mode)
        ss=target_segments(k,mode)
        assert list(a.cycle)==[r.cycle for r in ss]
        v=shape_grid(k,mode)
        g=np.arange(-180.,181.)
        L=np.array([likelihood(s,g,v,mode)[0]for s in ss])
        diff=np.max(abs(z['events']-L[:,:,90:271]))
        assert diff<.0001,diff
        np.savez_compressed(f,L=L)
    return np.load(f)['L']
class Score:
    def __init__(self,k,mode='reference',jitter=2.5,omit='none',span=45.,step=3.,wide=False):
        d,z=get(k,mode)
        self.k=k;self.mode=mode;self.jitter=jitter;self.omit=omit
        sel=np.ones(len(d),bool)
        if omit=='cheops':sel=d.sec.to_numpy()!=0
        elif omit=='c107' and k=='c':sel=d.sec.to_numpy()!=107
        elif omit=='107':sel=d.sec.to_numpy()!=107
        L=wider(k,mode) if wide else z['events']
        self.cyc=d.cycle.to_numpy()[sel]
        Y=L[sel].transpose(0,2,1)
        self.c=Y.max((1,2)).sum()
        Y=Y-Y.max((1,2),keepdims=True)
        if jitter:
            self.T=arr(np.log(np.maximum(1.e-290,gaussian_filter1d(np.exp(Y),jitter,axis=1,mode='nearest'))))
        else:self.T=arr(Y)
        self.prior=arr(z['shapes'][:,-1]-logsumexp(z['shapes'][:,-1]))
        self.ne,self.nt,self.ns=self.T.shape
        self.day=np.ptp(self.cyc)
        self.p=(self.cyc-self.cyc.min())/self.day
        r=int(round(span/step));self.grid=np.linspace(-span,span,2*r+1)
        left,right=np.meshgrid(self.grid,self.grid,indexing='ij')
        self.left=left.ravel();self.right=right.ravel();self.ng=len(self.left)
        self.D=arr((1.-self.p)*self.left[:,None]+self.p*self.right[:,None])
        wt=np.where(abs(self.left)==span,.5,1.)*np.where(abs(self.right)==span,.5,1.)
        self.lw=arr(np.log(wt/wt.sum()))
        self.base=self.calc(np.zeros((1,self.ne)))[0]
    def calc(self,K,keep=False):
        K=arr(K)
        assert K.ndim==2 and K.shape[1]==self.ne and np.isfinite(K).all()
        N=len(K)
        res=np.empty([N,self.ng] if keep else [N],float)
        ret=kernel()(N,self.ne,self.nt,self.ns,self.ng,*(v.ctypes.data for v in [K,self.D,self.T,self.prior,self.lw,res]),int(keep))
        assert ret==0
        return res
    def direct(self,K):
        out=[]
        for x in K:
            pos=x+self.D+self.nt//2
            bad=((pos<0.)|(pos>self.nt-1)).any(1)
            idx=np.clip(np.floor(pos).astype(int),0,self.nt-2)
            f=(pos-idx)[:,:,None]
            a=self.T[np.arange(self.ne),idx]
            b=self.T[np.arange(self.ne),idx+1]
            y=logsumexp(self.prior+(a+f*(b-a)).sum(1),axis=1)+self.lw
            y[bad]=-np.inf
            out.append(logsumexp(y))
        return np.array(out)
    def values(self,d,label='massive'):
        return arr(d[[label+'_'+self.k+'_'+str(c)for c in self.cyc]])
    def scores(self,d,label='massive'):
        return self.calc(self.values(d,label))-self.base
def check():
    vals=[]
    demo=load('demo')
    for k in ['b','c','long']:
        default=Score(k)
        u=default.values(demo)
        v=default.calc(u,True)
        scores=logsumexp(v,axis=1)-default.base
        assert np.allclose(scores[:16],default.direct(u[:16])-default.base,atol=1.e-9)
        for span,step,jitter,wide in [(45.,3.,2.5,False),(45.,1.5,2.5,False),(60.,2.,2.5,False),(60.,2.,2.5,True),(75.,2.5,2.5,True)]:
            start=time.monotonic()
            obj=Score(k,span=span,step=step,jitter=jitter,wide=wide)
            a=obj.calc(u)-obj.base
            diff=abs(a-scores)
            sel=scores>scores.max()-15.
            z=dict(k=k,span=span,step=step,jitter=jitter,wide=wide,all=len(a),main=int(sel.sum()),
                max_diff=np.max(diff[sel]),delta_integral=logsumexp(a)-logsumexp(scores),runtime=time.monotonic()-start)
            vals.append(z);print(z,flush=True)
    pd.DataFrame(vals).to_csv(J/'convergence.csv',index=False)
def ensemble(label,test='ref',mode='reference',jitter=2.5,omit='none',span=45.,step=3.,wide=False):
    t=time.monotonic()
    src=TRIAL/label
    meta=json.loads((src/'meta.json').read_text())
    dest=J/label;dest.mkdir(exist_ok=True)
    items=sorted(src.glob('*.parquet'))
    cases={k:Score(k,mode,jitter,omit,span,step,wide) for k in ('b','c')}
    for j,f in enumerate(items):
        out=dest/(test+'_'+f.name)
        if out.exists():continue
        d=pd.read_parquet(f)
        a=d[['trial','long_M']].copy()
        for k,c in cases.items():
            for name in ['massless','massive']:
                a[k+'_'+name]=c.scores(d,name)
        tmp=out.with_suffix('.tmp')
        a.to_parquet(tmp,index=False)
        tmp.replace(out)
        if j==0 or (j+1)%32==0:print('score',label,test,j+1,'/',len(items),round(time.monotonic()-t,2),flush=True)
    if len(items)*128<meta['proposed']:print('partial',label,len(items),'/',meta['proposed']//128,flush=True)
    print('score done',label,test,round(time.monotonic()-t,2),flush=True)
CASES={'ref':(), 'wide':('reference',2.5,'none',60.,2.,True),'red':('red',),'short':('shortsample',),
    'sap':('sap',),'shortsap':('shortsap',),'quad':('quad',),'tight':('reference',.7),'loose':('reference',6.),
    'tess':('reference',2.5,'cheops'),'omit':('reference',2.5,'c107'),'omitall':('reference',2.5,'107')}
if __name__=='__main__':
    for cmd in sys.argv[1:]:
        if cmd=='check':check();continue
        lab,*tests=cmd.split(':')
        for name in tests or ['ref']:ensemble(lab,name,*CASES[name])

