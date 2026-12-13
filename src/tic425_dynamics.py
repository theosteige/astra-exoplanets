"""Is the proposed architecture compatible with a nearly linear clock?

Use illustrative masses only. Short forward N-body check with TTVFast, and
REBOUND IAS15 cross-checks. No stability claim for the age of the system.
Photometric timing scores reuse TESS. They are an approximate likelihood
for separate events, conditional on the fixed template and nuisance fit.
"""
from tic425_joint import ensemble
from tic425_phot import *
import hip_dynamics as hd
import rebound,ttvfast
from scipy.special import logsumexp
from scipy.ndimage import gaussian_filter1d
from functools import lru_cache
import time
DY=HOME/'dynamics';DY.mkdir(exist_ok=True)
KEYS=['inner','catalog','long'];which={'inner':2,'catalog':1,'long':0}
@lru_cache(None)
def fits(tag):return ensemble(tag)
@lru_cache(None)
def timeshow(typ):
    return pd.read_parquet(HOME/'phase'/f'tcurve_{typ}.parquet')
def timing_matrix(typ):
    z=timeshow(typ)
    df=z.pivot(index='cy',columns='offset',values='gain')
    cyc=df.index.values
    assert np.all(np.diff(df.columns)==1.)
    y=df.to_numpy(copy=True);y-=np.max(y,axis=1)[:,None]
    return cyc,df.columns.to_numpy(),y
def llcurve(typ,span=50):
    cyc,offset,lt=timing_matrix(typ)
    # Independent flat epoch and period. Interpolate using endpoints as coordinates.
    u=np.arange(-span,span+.01,1.)
    w=(cyc-cyc[0])/(cyc[-1]-cyc[0])
    g=u[None,:,None]*(1.-w[:,None,None])+u[None,None,:]*w[:,None,None]
    g=g.reshape(len(w),-1)
    def likelihood(shifts=None,sigma=0.):
        mat=lt
        if sigma>0:
            mat=np.log(np.maximum(1.e-80,gaussian_filter1d(np.exp(lt),sigma,axis=1,mode='constant')))
        v=g if shifts is None else g+shifts[:,None]
        L=np.zeros(g.shape[1])
        for j in range(len(w)):L+=np.interp(v[j],offset,mat[j],left=-1.e20,right=-1.e20)
        return logsumexp(L)-np.log(L.size),L.max()
    return likelihood
def timings():
    items=[]
    for src in ['pdc','sap']:
        for kind in ['rot','sho']:
            for how in ['free','visits']:
                typ=f'{src}_{kind}_{how}_6'
                for span in [40.,80.]:
                    curve=llcurve(typ,span)
                    l0=curve()[0]
                    for s in [0.,.5,1.,2.,3.,5.,7.,10.,12.,15.,20.,30.,45.,60.]:
                        l,peak=curve(sigma=s)
                        items.append(dict(typ=typ,span=span,jitter=s,ll=l,delta=l-l0,peak=peak))
    x=pd.DataFrame(items);x.to_csv(DY/'jitter.csv',index=False)
    print(x[(x.jitter.isin([2.,5.,10.,15.,30.]))&(x.span==40)].pivot(index='typ',columns='jitter',values='delta').round(2).to_string())
@lru_cache(None)
def base():
    z=fits('rotation');v=z.median()
    core={};masks={}
    for k in KEYS:
        j=which[k];u=str(j)
        p=v['period'+u];ep=v['epoch'+u];b=v['b'+u]
        core[k]=(ep,p,v['hours'+u],b,v['radius'+u])
        if not j:
            r=pd.read_csv(HOME/'phase/times_pdc_rot_free_6.csv').query('width==50').sort_values('cy')
            n=r.cy.to_numpy();s=.5*(r.hi+r.lo).to_numpy()
            assert np.array_equal(n,timing_matrix('pdc_rot_free_6')[0])
        else:
            n=[]
            for sec in [13]+SECS:
                x=lc(T,sec)
                for i in cycles(x,p,ep,v['hours'+u]/24.):
                    if np.sum((abs(x.t-(ep+i*p))<v['hours'+u]/48.)&x.ok)>2:n.append(i)
            n=np.array(sorted(set(n)))
            s=np.ones(len(n))
        n0=round((hd.START-ep)/p)
        X=np.column_stack([np.ones(len(n)),n-n0])
        W=1./s**2
        masks[k]=n0,n,X,np.linalg.solve((X.T*W)@X,X.T*W)
    return core,masks
def setup():
    hd.START=1600.
    hd.BASE=base()[0]
    hd.project=lambda k:base()[1][k]
def run(masses,ev,ms,rs,inc=None,end=4870.,dt=.085):
    # Astrocentric osculating elements. Inclinations from joint median impact
    # at each draw's e, omega. Adjust to the measured mean slopes at each visit.
    m=hd.predict(KEYS,masses,ev,ms=ms,rs=rs,end=end,dt=dt,nit=6)
    return m
def sampleinfo(z,mode,rng):
    m0=np.array([4.,8.,8.5])
    ms=float(z.mstar);rs=float(z.rstar)
    e0=np.array([[z['ecos'+str(which[k])],z['esin'+str(which[k])]]for k in KEYS])
    if mode=='nominal':return m0,np.zeros((3,2)),.77,.729818
    if mode=='massive':m0=np.array([8.,25.,30.])
    m=np.exp(rng.uniform(np.log(m0*.50),np.log(m0*2.)))
    return m,e0,ms,rs
def measure(i,mode,st,curve,rng):
    mass,ev,ms,rs=sampleinfo(st,mode,rng)
    m=run(mass,ev,ms,rs)
    if m is None or m['error']>.1:return dict(i=i,mode=mode,ok=False,error=999. if m is None else m['error']),None
    h=m['out']['long'];cycles=h['cycle'];o=h['dtobs']
    ret=dict(i=i,mode=mode,ok=True,error=m['error'],iterations=m['nit'],ms=ms,rs=rs)
    for k,j in enumerate(KEYS):
        U=m['out'][j]
        ret.update({j+'_'+name:v for name,v in dict(mass=mass[k],ecos=ev[k][0],esin=ev[k][1],obs_rms=np.std(U['dtobs']),maxdt=abs(U['dtobs']).max(),allmax=abs(U['dt']).max()).items()})
    for j in [173,174,178,179]:ret['oc'+str(j)]=float(h['dt'][cycles==j][0])
    for nm,(L,null) in curve.items():ret['dll_'+nm]=L(o)[0]-null
    # minimum spacing in mutual Hill radii and noncrossing proxy at t_start
    s=hd.sim(m);os=s.orbits(primary=s.particles[0])
    for j in [0,1]:
        a=os[j];b=os[j+1]
        hill=.5*(a.a+b.a)*((mass[j]+mass[j+1])*hd.Mearth/(3.*ms))**(1./3.)
        ret[f'hill{j}']=(b.a-a.a)/hill
        ret[f'gap{j}']=(b.a*(1.-b.e)-a.a*(1.+a.e))/hill
    return ret,m
def go(mode,n,seed,begin=0):
    setup();rng=np.random.default_rng(seed)
    z=fits('rotation'if mode!='broad'else'broad')
    curve={}
    for nm in ['pdc','sap']:
        L=llcurve(nm+'_rot_free_6',span=36)
        curve[nm]=L,L()[0]
    rows=[];ver=[];t0=time.monotonic()
    for i in range(begin,begin+n):
        st=z.iloc[rng.integers(len(z))]
        ret,m=measure(i,mode,st,curve,rng)
        rows.append(ret)
        if m is not None and (i-begin in [0,31,127] or mode=='nominal'):
            u=hd.verify(m,[]);u['mode']=mode;u['i']=i;ver.append(u)
            print('check',mode,i,u.delta_sec.abs().max(),flush=True)
        if (i-begin+1)%32==0:print(mode,i+1,round(time.monotonic()-t0,1),flush=True)
    df=pd.DataFrame(rows);df.to_csv(DY/f'ensemble_{mode}_{seed}.csv',index=False)
    if ver:pd.concat(ver).to_csv(DY/f'verify_{mode}_{seed}.csv',index=False)
    print(mode,df.ok.mean(),df[['long_obs_rms','long_maxdt','oc179','dll_pdc','hill0','hill1','gap1']].quantile([.05,.50,.95]).round(4).to_string(),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='times':timings()
        else:
            mode,n,seed=arg.split(':')
            go(mode,int(n),int(seed))
