"""Refit the four shorter and three longer events at TOI-2256.
Use a reference interval equal to the observed separation, before
testing possible integer subdivisions in tic262_alias. There is a
resolved close companion, all eclipse depths are combined light."""
from multi_fit import *
import sys
T=262880065
SECS=[23,24,50,77]
OBS={24:0,50:1,77:2}
P0=731.7277;T0=1959.7218
Pshort=13.963193;Tshort=1938.822446
HOME=R/'tic262880065';HOME.mkdir(exist_ok=True)
def origin(name):
    long='short'not in name
    return SimpleNamespace(t=T,e=T0 if long else Tshort,p=P0 if long else Pshort,d=.212 if long else .1885,rate=1060. if long else 815.,u=.40,v=.244,full=[])
def windows4(name='main'):
    h=origin(name)
    for s,i in (list(OBS.items())if 'short'not in name else [(23,0),(23,1),(24,2),(24,3)]):
        if 'omit'+str(s) in name:continue
        mode='sap' if 'sap' in name else 'pdc'
        v=lc(T,s,mode)
        w=vis(v,T,h.e+i*h.p,h.d,i,fac=0.,binwin=3,degree=2 if 'quad' in name else 1,width=4.0 if 'wide' in name else 3.)
        assert w is not None
        yield w
def run(name='main',seed=583811,steps=2250,burn=930,nwalk=36,thin=6):
    f=HOME/f'fit_{name}_{seed}.parquet'
    if f.exists():return
    obj=Physical(T,name,specific=(origin(name),list(windows4(name))))
    rng=np.random.default_rng(seed);np.random.seed(seed)
    u=obj.initialize(nwalk,rng)
    timer=time.monotonic()
    s=emcee.EnsembleSampler(nwalk,obj.ndim,obj.logp,moves=[(emcee.moves.StretchMove(a=2.0),.80),(emcee.moves.DEMove(),.20)])
    print(T,name,seed,'visits',len(obj.s),'points',len(obj.y),'dim',obj.ndim,flush=True)
    for _ in s.sample(u,iterations=steps,progress=False):
        if s.iteration in [80,500,steps]:print(T,name,seed,s.iteration,'elapsed',round(time.monotonic()-timer,1),round(s.get_log_prob()[-1].max(),3),flush=True)
    a=s.get_chain(discard=burn,thin=thin,flat=True)
    d=obj.summarize(a)
    d['posterior']=s.get_log_prob(discard=burn,thin=thin,flat=True)
    d['ensemble']=seed;d['i']=np.arange(len(a))//nwalk;d['walker']=np.arange(len(a))%nwalk
    d.to_parquet(f.with_suffix('.part'),index=False);f.with_suffix('.part').replace(f)
    print(T,name,seed,'accept',np.round(np.mean(s.acceptance_fraction),3),'med',d[['epoch','period','k','b','depth','hours','rho']].median().round(7).tolist(),flush=True)
def samples(name='main'):
    return pd.concat([pd.read_parquet(f)for f in sorted(HOME.glob(f'fit_{name}_*.parquet'))],ignore_index=True)
if __name__=='__main__':
    for spec in sys.argv[1:]:
        a,b,c=spec.split(':')
        for k in range(int(c)):run(a,int(b)+k)
