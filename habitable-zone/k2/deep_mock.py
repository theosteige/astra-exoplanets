"""Pre-release deterministic simulations. No real star inputs."""
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from deep_kernel import build,fold,template,CAD,phase
from block19_catalog import emit
from deep_catalog import R

def mock(two=False,sign=1,activity=True,depth=2870.):
    rng=np.random.default_rng(5740019+int(two))
    camps=(5,18)if two else(6,)
    p,e,d=(18.71317,2317.472,.102)if two else(11.74895,2395.7417,.085)
    r=NS(role='discovery',train=camps,r=.232,mass=.211,prv=9.81,prg=13.99,pem=43.09)
    r.dur_h=1.815*r.r*(r.prg/r.mass)**(1./3.)
    data={}
    for c in camps:
        t={5:2306.55,6:2384.9,18:3418.7}[c]+CAD*np.arange({5:3560,6:3780,18:2340}[c])
        t=t[(rng.random(len(t))>.045)&(abs(t-np.median(t))>1.22)]
        a=rng.normal(size=len(t))
        n=645.*a+167.*np.roll(a,1)
        y=8400.*np.sin(2.*np.pi*t/12.43)+2500.*np.sin(2.*np.pi*t/.491)if activity else 0.
        f=n+y+rng.normal(size=len(t))*280.
        s=n+y+rng.normal(size=len(t))*530.+1000.*np.sin(2.*np.pi*t/.2462)
        if activity:
            for tc in (t[11],t[1650],t[1860]):f+=35000.*np.exp(-abs(t-tc)/.031);s+=35000.*np.exp(-abs(t-tc)/.031)
        z=NS(t=t,f=f,s=s,c=c,e=0,flag=np.zeros(len(t),int),reset=np.empty(0))
        data[c]=build(z,inject=(p,e,d,sign*depth))
    records,m=fold(data,r)
    found=[v for v in records if v['sign']==sign and max(abs(phase(v[k],p,e))for k in ('first','last'))<.65*d and abs(v['period']/p-1)<.002]
    bad=[v for v in records if v['sign']==-sign and max(abs(phase(v[k],p,e))for k in ('first','last'))<.65*d and abs(v['period']/p-1)<.002]
    result=dict(two=two,sign=sign,period=p,epoch=e,duration=d,activity=activity,depth=depth,
         n=len(records),first=found[0]['rank']if found else 0,z=found[0]['z']if found else 0.,wrong=bad[0]['rank']if bad else 0,
         freq0=data[camps[0]].par[0]['freq'],eligible=sum(v['eligible']for v in m))
    return result

def tests():
    out=[]
    for both in (False,True):
        for sign in (1,-1):
            for depth in (2800.,1650.):
                v=mock(both,sign,True,depth)
                print(v['two'],v['sign'],v['depth'],v['first'],round(v['z'],1),v['wrong'],v['eligible'],flush=True)
                out.append(v)
    assert all(z['first']==1 and z['wrong']==0 for z in out if z['depth']>=2700)
    emit(R/'mock.csv',pd.DataFrame(out))
if __name__=='__main__':tests()
