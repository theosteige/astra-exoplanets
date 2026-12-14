"""Synthetic sign test and algebra checks. No archive or observational file accessor."""
import sys
sys.path.insert(0,'design/interlock/imports')
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from repeat079_model import (CAD,R,DEPTH,PERIOD,EPOCH,DUR,projection,trapezoid,prediction,
    process,inject,filter_bank,mat,integrate,predict,REPEAT,GAP,phase)
from block19_catalog import emit
from search import mad
def simulate(seed,n):
    rng=np.random.default_rng(seed)
    t=np.arange(3418.5+rng.uniform(0,.1),3468.5,CAD)
    skip=rng.uniform(.20,.28)
    t=t[(np.mod(t,skip)>.014)&(rng.uniform(size=len(t))>.022)&(abs(t-3449.)>.65)]
    y=rng.normal(size=len(t))*1040.+rng.uniform(850.,4500.)*np.cos(2.*np.pi*t/rng.uniform(1.3,14.))
    f=y+rng.normal(size=len(y))*180.
    s=y+rng.normal(size=len(y))*650.
    return NS(e=-n-1,c=18,t=t,f=f,s=s,flag=np.zeros(len(t),int),reset=t[1:][np.diff(t)>1.5*CAD])
def verify():
    raw=simulate(242,0)
    s=process(raw)['full']
    s.rho=.327
    rng=np.random.default_rng(3141)
    tc=rng.uniform(min(s.t)+GAP,max(s.t)-GAP,137)
    d=rng.uniform(.04,.1,len(tc))
    a=filter_bank(s,tc,d)
    for i,x0 in enumerate(tc):
        k=abs(s.t-x0)<GAP
        x=s.t[k]-x0
        if a.A[i]<1.e-15:continue
        h=trapezoid(x,d[i])
        M=projection(x,s.sig,s.rho)
        assert np.isclose(a.A[i],h@M@h,rtol=1.e-9,atol=1.e-14)
        assert np.isclose(a.B[i],-h@M@s.y[k],rtol=1.e-9,atol=1.e-14)
    pred=prediction()
    g=mat(s,REPEAT,pred)
    g.A[:]=0.;g.B[:]=0.
    assert abs(integrate(g,1,pred).ln)<1.e-10
    rows=[]
    for j in range(12):
        a=simulate(754+j,j)
        shift=(j%4-1.5)*.087
        kind=('core','impulse','blank')[j//4]
        depth=(1.45*DEPTH if kind!='blank'else 0.)
        exp=NS(sign=1,epoch=EPOCH,period=PERIOD+shift/52.,duration=DUR,depth=depth,kind=kind)
        raw=inject(a,exp)
        scores=[]
        for sign in (1,-1):
            signed=NS(**{**vars(raw),'f':sign*raw.f,'s':sign*raw.s})
            stat=process(signed)
            result,=predict(stat,signs=[sign],aliases=j==0)
            scores.append(result)
            rows.append(dict(test=j,kind=kind,input_ppm=depth,**result))
        for k in scores[0]:
            if k=='sign':continue
            assert np.allclose(scores[0][k],scores[1][k],rtol=1.e-6,atol=1.e-6,equal_nan=True),(k,scores)
        print(j,kind,round(scores[0]['prediction'],2),round(scores[0]['impulse'],2),round(scores[0]['z'],2),scores[0]['qualify'],flush=True)
    return pd.DataFrame(rows)
if __name__=='__main__':emit(R/'synthetic.csv',verify())
