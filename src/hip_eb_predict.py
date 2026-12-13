"""Where would each of the P (non-alternating) stellar pairs put its other eclipse?
Predict using the posterior for the four fitted visits, and only assess data
outside all such windows. Qualitative sensitivity, not a second independent FPP.
"""
from hip_binary_evidence import *
from hip_groundcheck import BODIES,phase
from hip_auxlikelihood import projector,grid
from scipy.special import logsumexp
from functools import lru_cache
from scipy.optimize import brentq
BULK=ALT/'eb_predictions';BULK.mkdir(exist_ok=True)
@lru_cache(None)
def intervals(sec):
    z=native(sec)
    t=z['TIME'];y=z['PDCSAP_FLUX'];s=z['PDCSAP_FLUX_ERR'];q=z['QUALITY']
    good=np.isfinite(t+y+s)&(s>0)&(y>0)&(q==0)
    for lab,(p,e,k,b,h) in BODIES.items():
        # EPH is the ephemeris used to select raw data for each of the fits.
        excl=.70 if lab=='outer' else h/24.
        good&=abs(phase(t,p,e))>excl
    x=EPH['long']
    good&=abs(phase(t,x[1],x[0]))>.67
    return t[good],y[good],s[good]
def draw(branch,seed=4001,n=2048,seeds=None):
    files=sorted(EB.glob('main_'+branch+'_*.json'))
    if seeds is not None:files=[f for f in files if json.loads(f.read_text())['seed'] in seeds]
    data=[]
    for f in files:
        d=pd.read_parquet(f.with_suffix('.parquet'))
        data.append(d.assign(run=json.loads(f.read_text())['seed'],idx=d.index))
    d=pd.concat(data,ignore_index=True)
    # Stratify by the one-dimensional CDF after a reproducible shuffle.
    rng=np.random.default_rng(seed)
    d=d.iloc[rng.permutation(len(d))].reset_index(drop=True)
    u=(np.arange(n)+rng.random())/n
    j=np.searchsorted(np.cumsum(softmax(d.logwt.to_numpy())),u)
    return d.iloc[j].reset_index(drop=True)
def planned(r):
    # The star eclipsed in the complementary event has a/R = a/k.
    p=r.P;k=1./r.k;a=r.a*k;w=r.w+np.pi
    inc=np.arccos(r.b2*(1.+r.e*np.sin(w))/(a*(1.-r.e**2)))
    tc=r.epoch+p*.5+r.dt
    def sep(t):
        return batman._rsky._rsky(np.ascontiguousarray(t,dtype=float),0.,p,a,inc,r.e,w,1,1)
    def model(t):
        z=sep(t)
        loss=1.-batman._quadratic_ld._quadratic_ld(z,k,r.u2,r.v2,1)
        return loss*(1.-r.f)*r.light*1.e6
    if r.b2>=1.+k:return None
    def root(s):
        return brentq(lambda dx:sep(np.array([dx]))[0]-1.-k,*sorted([0.,s*p*.45]))
    a1,a2=root(-1.),root(1.)
    depth=model(np.array([0.]))[0]
    return p,tc,a1,a2,depth,model
def score(t,y,err,m):
    # Likelihood ratio for that *specific* held-out decrement versus no eclipse.
    X=np.c_[np.ones(len(t)),(t-np.mean(t))]
    Y=np.c_[y,y+m]
    l=[]
    for amp,rho in grid():
        c,f=projector(t,X,err,amp,rho)
        v=f(Y)
        l.append(c-.5*np.einsum('ij,ij->j',v,v))
    ll=logsumexp(l,axis=0)
    return float(ll[1]-ll[0])
def evaluate(r):
    g=planned(r)
    z=dict(run=r.run,idx=r.idx,light=r.light,q=r.m2/r.m1,e=r.e,m1=r.m1,m2=r.m2,bi=r.bi,
        flux=r.f,secflux=(1.-r.f)*r.light,dt=r.dt,visible=g is not None,physicalLD=(min(r.u2,r.u2+2.*r.v2,1.-r.u2-r.v2)>=0.),
        n=0,passages=0,both=0,depth=0.,duration=0.,peak=0.,min_gain=0.,max_gain=0.,gain=0.,worst=0.,frac=0.,phase=.5+r.dt/r.P)
    if g is None:return z
    p,tc,t1,t4,dep,func=g
    z.update(depth=dep,duration=(t4-t1)*24.)
    if not z['physicalLD']:return z
    size=min(3.,max(.67,2.75*(t4-t1)))
    for sec in SEC:
        t,y,err=intervals(sec)
        jj,kk=np.ceil((t.min()-tc-t4)/p),np.floor((t.max()-tc-t1)/p)
        for j in range(int(jj),int(kk)+1):
            cen=tc+p*j
            l,h=np.searchsorted(t,[cen-size,cen+size])
            sample=t[l:h];index=np.arange(l,h)
            for ids in np.split(index,np.flatnonzero(np.diff(sample)>.14)+1):
                if len(ids)<30:continue
                tt=t[ids];x=tt-cen
                inside=(x>t1)&(x<t4)
                if sum(inside)<5 or sum(~inside)<25:continue
                ty=(x[:,None]+np.array([-1.,0.,1.])[None,:]/2160.).ravel()
                mod=func(ty).reshape(-1,3).mean(1)
                norm=np.median(y[ids][~inside])
                obs=(y[ids]/norm-1.)*1.e6
                unc=err[ids]*(1.e6/norm)
                gain=score(tt,obs,unc,mod)
                z['n']+=int(sum(inside))
                z['passages']+=1;z['both']+=int(sum(x<t1)>=25 and sum(x>t4)>=25)
                z['gain']+=gain
                if gain<z['min_gain']:z.update(min_gain=gain,worst=cen)
                z['max_gain']=max(z['max_gain'],gain)
                z['peak']=max(z['peak'],mod.max())
                z['frac']=max(z['frac'],sum(inside)/720./(t4-t1))
    return z
def run(name,seed,n,spec=None):
    f=BULK/f'{name}_{seed}_{n}.parquet'
    if f.exists():return
    a=draw(name,seed,n,seeds=spec)
    tic=time.monotonic();rows=[]
    for j,r in enumerate(a.itertuples()):
        rows.append(evaluate(r))
        if (j+1)%128==0:print(name,j+1,'time',round(time.monotonic()-tic,1),'n-test',sum(i['n']>0 for i in rows),flush=True)
    b=pd.DataFrame(rows)
    b.to_parquet(f,index=False)
    print(name,n,'min-max',b.gain.min(),b.gain.max())
def gather():
    tab=[]
    for f in sorted(BULK.glob('*.parquet')):
        label,seed,n=f.stem.split('_')
        b=pd.read_parquet(f)
        assert len(b)==int(n)
        for l in [.5,.2,.1,.05,.01]:
            a=b[b.light<=l]
            if len(a)<1:continue
            tab.append(dict(name=label,seed=int(seed),n=len(a),cut=l,no_eclipse=sum(~a.visible),bad_ld=sum(~a.physicalLD),
                with_test=sum(a.n>0),two_sided=sum(a.both>0),some_full=sum(a.frac>.9),ratio_positive=sum(a.gain>0.),
                favored=sum(a.gain>5.),penalty5=sum(a.gain< -5.),penalty20=sum(a.gain< -20.),high_light=sum(a.light>.01),
                med_depth=a.depth.median(),median_gain=a.gain.median(),minimum=a.gain.min(),maximum=a.gain.max()))
    z=pd.DataFrame(tab)
    z.to_csv(ALT/'eb_predict.csv',index=False)
    print(z[z.cut==.5].round(2).to_string(index=False))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='gather':gather()
        else:
            c,sd,n,st=arg.split(':')
            run(c,int(sd),int(n),[int(x)for x in st.split(',')]if st else None)
