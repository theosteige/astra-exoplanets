"""Test the long-period interpretation of TOI-2482.01.
No identification of the eclipsed component is assumed. The fitted radius
ratio refers to the combined light of the pair. See reports/2482_prediction.md.
"""
from multi_fit import *
import sys
T=117938087
OTHERS[T]=[5,32]
SECS=[5,32,98,106,108,109]
OBS={5:-10,32:0,106:28,108:29}
P0=73.16618;T0=2187.828181;D0=.184
Pold=14.9315582
HOME=R/'tic117938087';HOME.mkdir(exist_ok=True)
def origin():
    return SimpleNamespace(t=T,e=T0,p=P0,d=D0,rate=1240.,u=.44,v=.235,full=[5,32])
def windows4(name='main'):
    h=origin()
    for s,i in OBS.items():
        if 'onlylate' in name and i<1:continue
        if 'onlyold' in name and i>1:continue
        if 'omit'+str(s) in name:continue
        mode=('sap' if 'qlp' not in name else 'pdc') if s<90 else ('sap' if 'sap' in name else 'pdc')
        v=lc(T,s,mode)
        w=vis(v,T,T0+i*P0,D0,i,fac=0.,binwin=3,degree=2 if 'quad' in name else 1,width=4.0 if 'wide' in name else 3.)
        assert w is not None
        yield w
def run(name='main',seed=583811,steps=2250,burn=930,nwalk=36,thin=6):
    f=HOME/f'fit_{name}_{seed}.parquet'
    if f.exists():return
    obj=Physical(T,name,specific=(origin(),list(windows4(name))))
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
