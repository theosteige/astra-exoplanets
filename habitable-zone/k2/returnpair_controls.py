"""Calibrate the fixed rule on spent visits and synthetic times before release."""
import sys,time
import numpy as np
import pandas as pd
from returnpair_predict import ROOT,ANCHOR,TRIALS,data,centers,WINDOW,read_draws,emit
from returnpair_score import assess,compact,rivals,shape,CAD,LABELS
from search import phase
from anchored_catalog import verify,read,FOCAL,CONTROL
from scipy.special import ndtri
from scipy.stats import qmc
from deep_kernel import baseline

def known():
    clocks=data()[0]
    for q in clocks[clocks.epic.isin(CONTROL)].itertuples():
        s=read(q.epic,5)
        case={k:(s.t,v,s.reset)for k,v in zip(LABELS,(s.f,s.s))}
        v=ndtri(qmc.Sobol(3,scramble=True,seed=q.epic).random_base2(5))
        z=np.vstack((v,-v))
        post=np.column_stack((q.epoch+.0025*z[:,0],np.full(len(z),q.period),q.duration*np.exp(.11*z[:,1]),
                             np.full(len(z),.135),q.depth*np.exp(.18*z[:,2])))
        res=assess(case,post,span=(s.t[0]-.01,s.t[-1]+.01))
        for r in compact(res):yield dict(epic=q.epic,key=q.key,**r)

def templates(q):
    pools=[]
    for c in (5,18):
        a=read(q.epic,c)
        # Subtract the >1 day trend, keep genuine correlated noise, flares,
        # gaps, flags, and both reductions jointly in 2.35-day blocks. Avoid
        # any block using an earlier nominal primary center.
        g=a.f-baseline(a.t,a.f,1.80);h=a.s-baseline(a.t,a.s,1.80)
        width=2.35
        for start in np.arange(a.t[0],a.t[-1]-width,width):
            if abs(phase(start+.5*width,q.period,q.epoch))<=.5*width+q.duration:continue
            u=(a.t>=start)&(a.t<start+width)
            if u.sum()<40:continue
            r=(a.reset>=start)&(a.reset<start+width)
            pools.append((a.t[u]-start,g[u],h[u],a.reset[r]-start))
    assert len(pools)>=20
    return pools

def bootstrap(pools,rng):
    left,top=WINDOW
    sample=[pools[i]for i in rng.integers(0,len(pools),35)]
    t,f,s,r=(np.concatenate([v[k]+(left+2.35*j if k in (0,3)else 0.)for j,v in enumerate(sample)])for k in range(4))
    # Joins can leave two adjacent cadences unusually close. Suppress the
    # second and count a reset proxy at the join.
    ok=(np.r_[100.,np.diff(t)]>.75*CAD)&(t<top)
    return t[ok],f[ok],s[ok],np.unique(np.r_[r[r<top],np.arange(left,top,2.35)])

def generate(t,f,s,reset,params,sign,mode):
    e,p,d,g,h=params
    if mode=='single':
        loss=h*shape(t-e-p*np.round((np.mean(WINDOW)-e)/p),d,g)
    else:
        if mode=='half':p/=2.
        elif mode=='double':p*=2.
        loss=h*shape(phase(t,p,e),d,g)
    return {k:(t,v-sign*scale*loss,reset)for k,v,scale in zip(LABELS,(f,s),(1.,.89))}

def controls(q,n):
    posts=read_draws();post=posts[q.key]
    control=rivals(q)
    center=np.median(post,axis=0)
    pool=templates(q)
    donors=[u for k,(u,active) in control.items()if active and 'dip'in k]
    donor=np.median(donors[0],axis=0)
    rng=np.random.default_rng(q.epic+732)
    early=time.monotonic()
    def record(observation,case,draw,sign,params):
        z=assess(observation,post,control)
        for v in compact(z):yield dict(epic=q.epic,key=q.key,case=case,draw=draw,applied=sign,
                  true_period=params[1],true_duration=params[2],source_depth=params[4],**v)
    # Empty, correct, half, double, single and an already selected competing
    # clock at idealized low noise. These test the logic rather than power.
    t=np.arange(WINDOW[0]+.0065,WINDOW[1],CAD)
    f=rng.normal(0.,q.depth*.115,len(t));s=.8*f+rng.normal(0.,q.depth*.099,len(t))
    r=t[::13]
    for mode in ['null','transit','half','double','single','alternative','gap']:
        params=donor if mode=='alternative'else center
        u=np.ones(len(t),bool)
        if mode=='gap':
            a=np.rint((t-center[0])/center[1])
            u=(abs(phase(t,*[center[1],center[0]]))>.34)|(a==round((np.mean(WINDOW)-center[0])/center[1]))
        for sign in ((0,)if mode=='null'else (1,-1)):
            obs=generate(t[u],f[u],s[u],r,params,sign,mode)
            yield from record(obs,'synthetic_'+mode,0,sign,params)
    for j in range(n):
        v=bootstrap(pool,rng)
        params=post[j]
        for sign in (0,1,-1):
            obs=generate(*v,params,sign,'transit')
            yield from record(obs,'resampled',j,sign,params)
        if j in (0,7,15,n-1):print(q.key,'block',j+1,round(time.monotonic()-early,1),flush=True)

def main(n=32):
    verify(ANCHOR)
    k=pd.DataFrame(known())
    cols=['key','sign','outcome','phase_z','family_rank','phase_pass','repeated','stress','corroborated','rivals','recovered']
    print(k[cols].round(3).to_string(index=False),flush=True)
    records=[]
    for q in data()[0].query('role=="primary"').itertuples():records.extend(controls(q,n))
    g=pd.DataFrame(records)
    a=g[g.case.str.startswith('synthetic')&g.sign.eq(g.applied)]
    print(a[['key','case','sign','phase_z','outcome','recovered']].round(2).to_string(index=False))
    b=g[g.case.eq('resampled')]
    rows=[]
    for j,x in b.groupby(['key','applied','sign']):
        rows.append(dict(key=j[0],injected=j[1],tested=j[2],n=len(x),covered=x.covered.sum(),phase=x.phase_pass.sum(),
             recurrence=x.repeated.sum(),compatible=x.consistent.sum(),recovered=x.recovered.sum(),median_z=x.phase_z.median()))
    y=pd.DataFrame(rows)
    print(y.round(3).to_string(index=False))
    if n==32:
        emit(ROOT/'known.csv',k);emit(ROOT/'rehearsal.csv.gz',g);emit(ROOT/'power.csv',y)
if __name__=='__main__':main(2 if '--trial'in sys.argv else 32)
