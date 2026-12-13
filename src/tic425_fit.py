"""TOI-2215 discovery fits using only the four two-minute sectors."""
from multi_fit import *
from multi_residual import template
from copy import copy
from pathlib import Path
T=425561347
SECS=[27,67,92,94]
HOME=R/f'tic{T}';HOME.mkdir(exist_ok=True,parents=True)
KEY='425561347_wf8b51761c5'
params=[(14.245071684587813,2044.15,2.30,1131.60,'trial'),(5.7772122377363,2040.86632,2.56341,1470.,'TOI-2215.01'),(2.216142,3803.2097,1.58,467.,'published-2.216')]
def origin(j):
    p,e,h,rate,label=params[j]
    return SimpleNamespace(t=T,e=e,p=p,d=h/24.,rate=rate,u=.417,v=.238,full=[],label=label)
def masks(time,j,f=.82):
    v=np.zeros(len(time),bool)
    for l,(p,e,h,r,name)in enumerate(params):
        if l!=j:v|=abs(delta(time,p,e))<f*h/24.
    return v
def windows4(j,name):
    h=origin(j)
    for s in SECS:
        if 'omit'+str(s)in name:continue
        v=copy(lc(T,s,'sap'if'sap'in name else'pdc'))
        if 'pass'not in name:v.ok=v.ok&~masks(v.t,j,.94 if 'strict'in name else .82)
        for cy in cycles(v,h.p,h.e,h.d):
            if 'drop'+str(cy)in name.split('_'):continue
            tc=h.e+cy*h.p
            w=vis(v,T,tc,h.d,cy,fac=0.,binwin=1 if 'native'in name else 3,degree=2 if 'quad'in name else 1,width=4.2 if 'wide'in name else 3.)
            if w is not None:yield w
def run(j,name,seed,steps=2350,burn=1050,nwalk=36,thin=6):
    f=HOME/f'j{j}_{name}_{seed}.parquet'
    if f.exists():return
    obj=Physical(T,name,specific=(origin(j),list(windows4(j,name))))
    rng=np.random.default_rng(seed);np.random.seed(seed)
    u=obj.initialize(nwalk,rng);timer=time.monotonic()
    s=emcee.EnsembleSampler(nwalk,obj.ndim,obj.logp,moves=[(emcee.moves.StretchMove(a=2.0),.80),(emcee.moves.DEMove(),.20)])
    print('start',j,name,seed,'visits',len(obj.s),obj.cy.tolist(),'points',len(obj.y),flush=True)
    s.run_mcmc(u,steps,progress=False)
    a=s.get_chain(discard=burn,thin=thin,flat=True)
    d=obj.summarize(a)
    d['posterior']=s.get_log_prob(discard=burn,thin=thin,flat=True)
    d['ensemble']=seed;d['i']=np.arange(len(a))//nwalk;d['walker']=np.arange(len(a))%nwalk
    d.to_parquet(f.with_suffix('.part'),index=False);f.with_suffix('.part').replace(f)
    print('fit',j,name,seed,round(time.monotonic()-timer,2),round(s.acceptance_fraction.mean(),3),d[['epoch','period','k','b','depth','hours','rho']].median().round(7).tolist(),flush=True)
def samples(j=0,name='main'):
    return pd.concat([pd.read_parquet(f)for f in sorted(HOME.glob(f'j{j}_{name}_*.parquet'))if f.stem.rsplit('_',1)[0]==f'j{j}_{name}'],ignore_index=True)
@lru_cache(None)
def body(j,name='main'):
    return SimpleNamespace(label=params[j][-1],**samples(j,name).median(numeric_only=True).to_dict())
def summary():
    rows=[]
    for a in sorted(set(f.stem.rsplit('_',1)[0]for f in HOME.glob('j*_*.parquet'))):
        tag,name=a.split('_',1);j=int(tag[1:]);x=samples(j,name)
        for k in 'epoch period k b depth hours rho ingress lnamp lnrho posterior'.split():
            if k not in x:continue
            m,l,h,v,w=values(x[k]);n=x.ensemble.nunique()
            r=rhat(x[k].values.reshape(n*2,-1))if n>1 else np.nan
            rows.append(dict(j=j,name=name,key=k,mid=m,lo=l,hi=h,q025=v,q975=w,runs=n,rhat=r))
    b=pd.DataFrame(rows);b.to_csv(HOME/'summary.csv',index=False)
    print(b.pivot(index=['j','name'],columns='key',values='mid')[['period','epoch','depth','k','b','hours','rho']].round(6).to_string(),flush=True)
if __name__=='__main__':
    for spec in sys.argv[1:]:
        if spec=='summary':summary();continue
        j,name,seed,n,*extra=spec.split(':')
        for i in range(int(n)):run(int(j),name,int(seed)+i,*map(int,extra))
