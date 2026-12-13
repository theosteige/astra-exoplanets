"""What fraction of an explicit family of companions evades each test?
Each proposal set is a scrambled Sobol sample in the seven orbital parameters.
These are conditional distributions for sensitivity, not empirical occurrence rates.
"""
from hip_wide import *
import time
PROB=OUT/'host_comparison'/'companion_weights'
PROB.mkdir(exist_ok=True,parents=True)
EDGES=np.unique(np.r_[.08/M1,np.arange(.10,.95,.025),.95,.97,.98,.99,.995,.998,.999,.9995,1.])
EDGES=EDGES[(EDGES<=1.)&(EDGES>=.08/M1)]
MODES=('all','beyond3','beyond10','farperi','tight')
def classify(x):
    d=eval_batch(x,laws=('twin',))['twin']
    pos=Orbits(x).evaluate(np.array([2020.73,2025.75,2026.76]))
    d['close']=np.max(np.hypot(*pos),axis=1)<5000.
    return d
def batch(seed,power=20,circ=False):
    file=PROB/f'weights_{int(circ)}_{seed}_{power}.csv'
    if file.exists():return
    start=time.monotonic()
    x=draw(power,seed,circ)
    vals={}
    for j in range(0,len(x),3072):
        d=classify(x[j:j+3072])
        q=d.q.to_numpy()
        b=np.searchsorted(EDGES,q,side='right')-1
        assert np.all((b>=0)&(b<len(EDGES)-1))
        m=np.stack((np.ones(len(d),bool),d.a>3.,d.a>10.,d.peri>3.,d.a<10.))
        kinds={'none':np.ones(len(d),bool),'close':d.close,'imaging':d.image&d.close,
               'softimage':(d.im<1.)&d.close,'loose':d.loose&d.close,'strict':d.all3&d.close,
               'norv':d.no_rv&d.close,'noastro':d.both&d.close,'primary_rv':d.phys&d.close}
        for kind,sel in kinds.items():
            for name,cut in zip(MODES,m):
                key=(name,kind)
                v=np.bincount(b[cut&np.array(sel)],minlength=len(EDGES)-1)
                vals[key]=vals.get(key,0)+v
    rows=[]
    for (name,kind),val in vals.items():
        den=vals[name,'none']
        for lo,hi,n,k in zip(EDGES,EDGES[1:],den,val):
            rows.append(dict(seed=seed,power=power,circ=circ,mode=name,method=kind,lo=lo,hi=hi,n=n,k=k))
    r=pd.DataFrame(rows)
    r.to_csv(file,index=False)
    print(seed,circ,'elapsed',round(time.monotonic()-start,1),'strict',vals['all','strict'].sum(),'loose',vals['all','loose'].sum(),flush=True)
def total():
    v=pd.concat([pd.read_csv(p) for p in sorted(PROB.glob('weights_*.csv'))])
    tab=v.groupby(['circ','mode','method','lo','hi'],as_index=False,observed=True)[['n','k']].sum()
    assert (tab.n>0).all()
    tab['fraction']=tab.k/tab.n
    tab['se_binomial']=np.sqrt(tab.fraction*(1.-tab.fraction)/tab.n)
    tab['smooth']=(tab.k+.5)/(tab.n+1.)
    tab.to_csv(PROB/'summary.csv',index=False)
    print(tab[(tab['mode']=='beyond3')&(tab.lo>.97)&(tab.method=='strict')&~tab.circ][['lo','hi','n','k','fraction']].round(6).to_string(index=False))
if __name__=='__main__':
    for a in sys.argv[1:]:
        if a=='total':total();continue
        seed,reps,exp,circ=map(int,a.split(':'))
        for j in range(reps):batch(seed+j,exp,bool(circ))
