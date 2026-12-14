"""Before release, use only deterministic artificial C5+C18-shaped campaign blocks."""
from types import SimpleNamespace as NS
import numpy as np,pandas as pd,sys
from deep_kernel import build,fold,CAD,phase,template
from twovisit_catalog import R,emit,subset
from twovisit_profile import challenge
from deep_run import eligible,probe,trial
from deep_diagnostics import match
def mock(case,sg,seed=75841983):
    r=NS(epic=11,train=(5,18),test=(16,),role='discovery',r=.241,mass=.222,prv=10.,prg=14.2,pmg=43.,pem=46.5,lum=.0052)
    p,e,d=17.291,2308.384,.080
    r.dur_h=1.815*r.r*(r.prg/r.mass)**(1./3.)
    rng=np.random.default_rng(seed)
    a={}
    for c,t0,n in ((5,2306.,3550),(18,3420.,2350)):
        t=t0+np.arange(n)*CAD
        t=t[(rng.random(n)>.045)&(abs(t-t0-30.)>1.1)]
        f0=rng.normal(size=len(t))*620.
        x=phase(t,p,e);loss=3100.*template(t,p,e,d,CAD)
        flag=abs(x+1.1)<.06
        if case=='one_visit' and c==18:loss[:]=0.
        if case=='other_sign'and c==18:loss=-loss
        if case=='blank':loss[:]=0.
        if case=='impulse':loss=(abs(x)<.5*CAD)*3100.*.865*d/CAD
        if case=='rotation':loss=5400.*np.cos(2.*np.pi*(t-e)*10./p)
        if case=='flagged'and c==18:flag=abs(x)<(d+CAD)*.5
        f=sg*(f0-loss+500.*rng.normal(size=len(t)))
        s=sg*(f0-.89*loss+690.*rng.normal(size=len(t)))
        u=NS(t=t,f=f,s=s,c=c,e=11,flag=np.zeros(len(t),int),reset=np.array([]))
        a[c]=NS(basic=u,clean=subset(u,~flag),strict=subset(u,~flag),marked=t[flag])
    return r,a,dict(period=p,epoch=e,duration=d,sign=sg,duration_ratio=1.)
def run(folded=False):
    if folded:
        rows=[]
        for model in ('pulse','blank'):
            for sg in (1,-1):
                if model=='blank' and sg<0:continue
                r,g,q=mock(model,sg)
                x={c:build(a.clean)for c,a in g.items()}
                records,grids=fold(x,r)
                for sign in (1,-1):
                    c=dict(q,sign=sign)
                    ok=[a for a in records if a['sign']==sign and eligible(a)]
                    same=[a for a in ok if match(a,c['period'],c['epoch'],c['duration'])]
                    def passed(a):
                        return probe(x,r,a)[0]['screen']and challenge(g,a)[0]['profile_pass']
                    rec=dict(model=model,sg=sg,sign=sign,matched=len(same),joint=sum(map(passed,same)),other=sum(map(passed,ok)),**trial(records,r,c))
                    print(rec,flush=True)
                    rows.append(rec)
        return pd.DataFrame(rows)
    rows=[]
    for case in ('pulse','blank','impulse','rotation','flagged','one_visit','other_sign'):
        for sg in (1,-1):
            r,a,q=mock(case,sg)
            x={c:build(v.clean)for c,v in a.items()}
            for sign in (sg,-sg):
                v=dict(q,sign=sign)
                d=probe(x,r,v)[0]
                h,g=challenge(a,v)
                data=dict(model=case,sg=sg,test_sign=sign,aligned=sg==sign,score=d['combined'],broad=d['screen'],
                         joint=d['screen']and h['profile_pass'],**h)
                rows.append(data)
    f=pd.DataFrame(rows)
    print(f[f.aligned&(f.sg==1)][['model','score','broad','shape_z','shape_visit','ln_impulse','ln_pulses','profile_pass','joint']].round(2).to_string(index=False))
    return f
if __name__=='__main__':
    blind='--blind'in sys.argv
    d=run(blind)
    if '--save'in sys.argv:emit(R/('mock_blind.csv'if blind else'mock.csv'),d)
