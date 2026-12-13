"""Refit catalog transits after keeping them distinct from additional signals."""
from multi_spatial import *
from copy import copy
K=U/'catalog';K.mkdir(exist_ok=True)
def cases(t):
    return [SimpleNamespace(t=t,key=r.pl_name,e=r.t0,p=r.pl_orbper,d=r.pl_trandur/24.,rate=r.depth)for r in signals(t).itertuples()]
def star0(q):
    t=q.t
    h=copy(star(t));h.p=q.p;h.e=q.e;h.d=q.d;h.rate=q.rate
    return h
def veto(t,x,key,include=True):
    mask=np.zeros_like(x,dtype=bool)
    for r in cases(t):
        if r.key!=key:
            mask|=abs(delta(x,r.p,r.e))<.82*r.d
    if include:
        c=cand(t)
        mask|=abs(delta(x,c.period,c.epoch))<.78*c.days
    return mask
def getvis(q,name='main',binwin=4):
    t=q.t;h=star0(q);arr=[]
    for s in sorted(h.secs+(h.full if 'train'not in name else [])):
        v=copy(lc(t,s,mode='sap'if'sap'in name else'pdc'))
        v.ok=v.ok&~veto(t,v.t,q.key,include='blind'not in name)
        for i in cycles(v,h.p,h.e,h.d):
            w=vis(v,t,h.e+i*h.p,h.d,i,fac=0,binwin=binwin,degree=2 if 'quad'in name else 1)
            if w is not None:arr.append(w)
    return arr
def samples(q):
    arr=getvis(q,binwin=1)
    h=star0(q)
    out=[]
    for v in arr:
        z=evaluate(v,q.rate)
        out.append(dict(key=q.key,**z))
    d=pd.DataFrame(out);d.to_csv(K/(q.key+'_visits.csv'),index=False)
    if len(d):
        print(q.key,len(d),'log',round(d.delta.sum(),2),'z med',round(d.sc.median(),2),
          [(s,round(g.delta.sum(),1),len(g),round(g.depth.mean()))for s,g in d.groupby('s')],flush=True)
    return d
def chain(q,name='main',seed=191542,steps=1800,burn=800,nwalk=36):
    f=K/f'{q.key}_{name}_{seed}.parquet'
    if f.exists():return
    h=star0(q)
    arr=getvis(q,name,4 if q.p>6. else 5)
    if len(arr)<2:return
    obj=Physical(q.t,name,specific=(h,arr))
    rng=np.random.default_rng(seed);np.random.seed(seed)
    u=obj.initialize(nwalk,rng)
    st=time.monotonic()
    print('starting',q.key,name,seed,'visits',len(arr),'points',len(obj.x),'dim',obj.ndim,flush=True)
    s=emcee.EnsembleSampler(nwalk,obj.ndim,obj.logp,moves=[(emcee.moves.StretchMove(a=2.0),.8),(emcee.moves.DEMove(),.2)])
    s.run_mcmc(u,steps,progress=False)
    x=s.get_chain(discard=burn,thin=5,flat=True)
    d=obj.summarize(x)
    d['ensemble']=seed;d['i']=np.arange(len(x))//nwalk;d['walker']=np.arange(len(x))%nwalk
    d.to_parquet(f.with_suffix('.part'),index=False);f.with_suffix('.part').replace(f)
    print(q.key,name,seed,'elapsed',round(time.monotonic()-st,1),'accept',round(s.acceptance_fraction.mean(),3),'med',
          d[['epoch','period','k','b','depth','hours','rho']].median().round(7).tolist(),flush=True)
def read(q,name='main'):
    return pd.concat([pd.read_parquet(f)for f in sorted(K.glob(f'{q.key}_{name}_*.parquet'))],ignore_index=True)
def known(t):
    return [SimpleNamespace(**read(q).median(numeric_only=True).to_dict(),label=q.key)for q in cases(t)]
def summary(ts):
    arr=[]
    for t in ts:
        for q in cases(t):
            d=read(q)
            for k in d.columns:
                if k in ['ensemble','i','walker']:continue
                nr=d.ensemble.nunique();med,minus,plus,lo,hi=values(d[k])
                val=rhat(d[k].to_numpy().reshape(nr*2,-1))if nr>1 else np.nan
                arr.append(dict(tic=t,name=q.key,key=k,med=med,minus=minus,plus=plus,lo=lo,hi=hi,rhat=val,runs=nr))
    u=pd.DataFrame(arr);u.to_csv(K/'summary.csv',index=False)
    print(u.pivot(index='name',columns='key',values='med')[['epoch','period','depth','k','b','hours','rho']].round(5).to_string())
if __name__=='__main__':
    ts=[B,A,J,G]
    sel=[q for t in ts for q in cases(t)]
    if 'visits'in sys.argv:
        for q in sel:samples(q)
    for arg in sys.argv[1:]:
        if arg in ['visits','summary']:continue
        name,seed=arg.split(':')
        for j,q in enumerate(sel):
            try:chain(q,name=name,seed=int(seed)+j)
            except Exception:traceback.print_exc(limit=4)
    if 'summary'in sys.argv:summary(ts)
