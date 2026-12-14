"""Repeat signed controls with the exact quality cuts and existing D noise."""
import time
import numpy as np,pandas as pd
from returnpair_controls import generate,templates,LABELS,phase,CAD,WINDOW,read_draws,data,emit,rivals,ROOT
from returnpair_clean import score,evaluate
from returnpair_band import verify,ANCHOR,load,BAND,OPT,MASK
from scipy.special import ndtri
from scipy.stats import qmc
def templates_with_masks(q,all0):
    pieces=templates(q);masks=[]
    for c in (5,18):
        a=all0[q.epic,c];r=a.raw
        for start in np.arange(r.t[0],r.t[-1]-2.35,2.35):
            if abs(phase(start+1.175,q.period,q.epoch))<=1.175+q.duration:continue
            u=(r.t>=start)&(r.t<start+2.35)
            if u.sum()<40:continue
            assert np.array_equal(pieces[len(masks)][0],r.t[u]-start)
            masks.append(a.q[u]|r.flag[u])
    assert len(pieces)==len(masks)
    return [(*piece,q0)for piece,q0 in zip(pieces,masks)]

def bootstrap(pools,rng):
    left,top=WINDOW
    sample=[pools[i]for i in rng.integers(0,len(pools),35)]
    t,f,s,r,q=(np.concatenate([v[k]+(left+2.35*j if k in (0,3)else 0)for j,v in enumerate(sample)])for k in range(5))
    ok=(np.r_[100.,np.diff(t)]>.75*CAD)&(t<top)
    return t[ok],f[ok],s[ok],np.unique(np.r_[r[r<top],np.arange(left,top,2.35)]),q[ok]

def known(q,all0):
    old=all0[q.epic,5];s=old.raw
    case={k:(s.t,v,s.reset)for k,v in zip(LABELS,(s.f,s.s))}
    z=ndtri(qmc.Sobol(3,scramble=True,seed=q.epic).random_base2(5));z=np.vstack((z,-z))
    post=np.column_stack((q.epoch+.0025*z[:,0],np.full(len(z),q.period),q.duration*np.exp(.11*z[:,1]),
                       np.full(len(z),.135),q.depth*np.exp(.18*z[:,2])))
    g=score(case,s.flag|old.q,post,span=(s.t[0]-.01,s.t[-1]+.01))
    for x in evaluate(g)['rows']:yield dict(epic=q.epic,key=q.key,**x)
def calibrate(q,all0):
    start=time.monotonic();draws=read_draws();post=draws[q.key]
    control=rivals(q)
    pools=templates_with_masks(q,all0)
    center=np.median(post,axis=0)
    rng=np.random.default_rng(q.epic+732)
    # Same initial synthetic calendar and RNG draws as the unmasked pass.
    t=np.arange(WINDOW[0]+.0065,WINDOW[1],CAD);f=rng.normal(0.,q.depth*.115,len(t));s=.8*f+rng.normal(0.,q.depth*.099,len(t))
    r=t[::13]
    ids=np.rint((t-q.epoch)/q.period);on=abs(phase(t,q.period,q.epoch))<=.5*(q.duration+CAD)
    alt=np.median(next(u for k,(u,active)in control.items()if active and 'dip'in k),axis=0)
    for mode in ('null','transit','single','double','half','alternative','all_flagged','one_clean','gap'):
        params=alt if mode=='alternative'else center
        w=np.zeros(len(t),int);ok=np.ones(len(t),bool)
        few=ids!=round((np.mean(WINDOW)-q.epoch)/q.period)
        if mode=='all_flagged':w[on]=OPT
        if mode=='one_clean':w[few&on]=OPT
        if mode=='gap':ok=(abs(phase(t,q.period,q.epoch))>.34)|~few
        for sg in ((0,)if mode=='null'else (1,-1)):
            obs=generate(t[ok],f[ok],s[ok],r,params,sg,mode)
            v=score(obs,w[ok],post,control)
            for x in evaluate(v)['rows']:yield dict(epic=q.epic,key=q.key,experiment=mode,draw=0,injected=sg,**x)
    for j in range(32):
        *v,mask=bootstrap(pools,rng)
        for sg in (0,1,-1):
            obs=generate(*v,post[j],sg,'transit')
            r=score(obs,mask,post,control)
            for x in evaluate(r)['rows']:yield dict(epic=q.epic,key=q.key,experiment='resampled',draw=j,injected=sg,**x)
        if j in (0,7,15,31):print(q.key,'band',j+1,round(time.monotonic()-start,1),flush=True)
def main():
    verify(ANCHOR)
    all0,metadata,flags=load()
    q=data()[0]
    known0=pd.DataFrame([x for r in q.query('role=="control"').itertuples()for x in known(r,all0)])
    print(known0[['key','sign','eligible','phase_z','family_rank','recovered']].round(4).to_string(index=False),flush=True)
    g=pd.DataFrame([x for r in q.query('role=="primary"').itertuples()for x in calibrate(r,all0)])
    y=g[g.experiment.eq('resampled')]
    z=y.groupby(['key','injected','sign']).agg(n=('recovered','size'),covered=('covered','sum'),passed_base=('base_pass','sum'),
             reliable=('reliable','sum'),recovered=('recovered','sum'),median=('phase_z','median')).reset_index()
    print(z.round(3).to_string(index=False))
    print(g[(g.experiment!='resampled')&g.recovered][['key','experiment','injected','sign','outcome']].to_string(index=False))
    emit(BAND/'known.csv',known0);emit(BAND/'controls.csv.gz',g);emit(BAND/'power.csv',z)
if __name__=='__main__':main()
