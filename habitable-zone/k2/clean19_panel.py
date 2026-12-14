"""Choose a gap weight using a fixed mock panel. Never inspect archival fluxes here."""
from types import SimpleNamespace
import json
import numpy as np
import pandas as pd
from clean19_data import ROOT,pin,emit,flatten,match
from clean19_kernel import search,CAD
from block19_kernel import matching,phase,shape

POLICIES=('strict','balanced','adaptive')


def inputs(k):
    # The previous three tests are excluded from the selection panel.
    rng=np.random.default_rng(22101297+1427*k)
    r=SimpleNamespace(role='discovery',epic=0,r=.27,mass=.245,prv=7.,prg=15.,pem=59.,dur_h=1.86)
    t0=2306.0
    t=t0+np.arange(3690)*CAD
    inv=dict(left=t0+28.,right=t0+47.)
    available=((t<inv['left']-.29)|(t>inv['right']+.29))
    arms=[];donors={}
    for i in range(10):
        part=[]
        for mask in (t<inv['left'],t>inv['right']):
            keep=available&mask&(rng.random(len(t))>.022)
            keep[(np.arange(len(t))-3)%12==0]=False
            z=t[keep]
            y=rng.normal(size=len(z))*365.+610.*np.cos(z*2*np.pi/4.413)
            y[110]-=5400.;y[200]+=5400.
            if i==0:
                # Both signed excursions and small roll-correlated ramps.
                edges=np.flatnonzero(np.diff(z)>1.5*CAD)
                for j in edges:
                    if j>=3 and rng.random()<.16:
                        y[j-3:j+1]+=rng.choice((-1.,1.))*rng.uniform(550.,3450.)*np.array([.21,.51,.81,1.])
            part.append((z,y))
        if not i:arms=part
        else:donors[i]=part
    index,masked=match(arms,donors)
    ref={e:tuple(flatten(b)for b in pair)for e,pair in donors.items()}
    # Sweep orbital phases relative to the pointing cadence.
    p=rng.uniform(7.7,17.1);e=t0+rng.uniform(35.,39.)
    d=r.dur_h/24.*rng.uniform(.69,1.16)*(p/r.prg)**(1./3.)
    return r,inv,masked,ref,p,e,d,rng.uniform(1170.,1980.)


def run():
    rows=[]
    for k in range(24):
        r,inv,blocks,ref,p,e,d,depth=inputs(k)
        if k==16:
            # Use only the first sixteen mocks, then run the chosen rule
            # unchanged on eight new stars. Policy ordering breaks exact ties.
            def value(policy):
                z=[q for q in rows if q['policy']==policy]
                return (sum(q['recovered']for q in z),-sum(q['false']for q in z))
            chosen=max(POLICIES,key=value)
            print('Choice',chosen,{a:value(a)for a in POLICIES},flush=True)
        for sign in (1,-1):
            a=[(x,y-sign*depth*shape(phase(x,p,e),d))for x,y in blocks]
            prior=[flatten(b)for b in a]
            for policy in (POLICIES if k<16 else (chosen,)):
                hits,stats,_,_=search(r,a,ref,inv,prior,policy)
                ok=[q for q in hits if q['sign']==sign and matching(q,p,e,d)]
                bad=sum(q['order']>=5.25 and q['drop']>=3.5 and q['min_arm']>=2.
                        and not matching(q,p,e,d) for q in hits)
                rows.append(dict(case=k,sign=sign,policy=policy,selection=k<16,period=p,epoch=e,duration=d,
                             depth=depth,recovered=bool(ok),rank=ok[0]['rank']if ok else None,false=bad))
        print('Synthetic pair',k,'done',flush=True)
    frame=pd.DataFrame(rows)
    print(frame.groupby(['selection','policy','sign'])[['recovered','false']].sum(),flush=True)
    emit(ROOT/'panel.csv',frame)
    pin(ROOT/'chosen.json',(json.dumps(dict(policy=chosen,selection_arms=32,held_mock_arms=16),indent=2)+'\n').encode())


if __name__=='__main__':run()
