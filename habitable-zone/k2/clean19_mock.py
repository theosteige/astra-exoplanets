"""Synthetic signed sensitivity, gap-transfer and common-mode tests."""
from types import SimpleNamespace
import json
import numpy as np
from clean19_data import ROOT,pin,flatten,common,match
from clean19_kernel import search,CAD
from block19_kernel import matching,phase,shape


def check(policy='strict'):
    r=SimpleNamespace(role='discovery',epic=0,r=.27,mass=.245,prv=7.,prg=15.,pem=59.,dur_h=1.86)
    t0=2306.0
    rng=np.random.default_rng(9431859)
    t=t0+np.arange(3660)*CAD
    inv=dict(left=t0+28.,right=t0+47.)
    available=((t<inv['left']-.29)|(t>inv['right']+.29))
    arms=[];donors={}
    for i in range(10):
        part=[]
        for mask in (t<inv['left'],t>inv['right']):
            keep=available&mask&(rng.random(len(t))>.032)
            keep[(np.arange(len(t))-3)%12==0]=False
            z=t[keep]
            y=rng.normal(size=len(z))*340.+460.*np.cos(z*2*np.pi/3.473)
            y[100]-=5400.
            y[200]+=5400.
            part.append((z,y))
        if not i:arms=part
        else:donors[i]=part
    index,masked=match(arms,donors)
    assert index in donors and all(len(a[0])<len(b[0])for a,b in zip(masked,arms))
    # Known simultaneous impulse in a separate synthetic peer ensemble.
    z=np.zeros(130);z[65]=4.
    ensemble={i:[(np.arange(130)*CAD,z,1.,{})]for i in range(10)}
    c,w=common(ensemble[0][0][0],ensemble,0)
    assert w[65]<.1 and np.sum(w<1.)==1
    reference={e:tuple(flatten(b)for b in pair)for e,pair in donors.items()}
    trials=[]
    for p,e,d in [(7.95516,t0+32.321,.058),(13.481,t0+36.111,.081),(17.388,t0+40.490,.089)]:
        for sg in (1,-1):
            a=[(x,sg*(y-1430.*shape(phase(x,p,e),d)))for x,y in masked]
            m={j:[(x,sg*y,s,rot)for x,y,s,rot in v]for j,v in reference.items()}
            hits,stats,model,clean=search(r,a,m,inv,policy=policy)
            ok=[q for q in hits if q['sign']==sg and matching(q,p,e,d)]
            best=ok[0] if ok else {}
            supported=[]
            for tau in e+np.arange(-12,13)*p:
                for t,y in masked:
                    if t[0]<=tau<=t[-1]:
                        h=shape(t-tau,d)
                        supported.append(round(float(h.sum()*CAD/(.87*d)),4))
            trials.append(dict(p=p,sign=sg,fit=round(best['period'],8)if ok else None,rank=best.get('rank'),
                               z=round(best['z'],6)if ok else None,n=best.get('n'),area=supported))
    for a,b in zip(trials[::2],trials[1::2]):
        assert all(a[k]==b[k]for k in ('p','fit','rank','z','n'))
    assert sum(q['fit']is not None for q in trials)>=2
    result=dict(peers=len(donors),donor=index,observed=sum(len(t)for t,_ in arms),
                with_gaps=sum(len(t) for t,_ in masked),shared_impulse_weight=w[65],tests=trials)
    print(result,flush=True)
    pin(ROOT/('synthetic.json'if policy=='strict'else 'review_original.json'),(json.dumps(result,indent=2)+'\n').encode())


if __name__=='__main__':
    import sys
    if '--review'in sys.argv:check(json.loads((ROOT/'chosen.json').read_bytes())['policy'])
    else:check()
