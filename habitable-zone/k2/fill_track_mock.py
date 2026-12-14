"""Synthetic local-trajectory checks, plus a veto demonstration on publicized old windows."""
from pathlib import Path
import sys
from types import SimpleNamespace as NS
import numpy as np
import pandas as pd
from fill_track_data import PLAN,FIRST,read,emit,offline,PRIOR,stamp
from fill_track_score import CAD,GRID,DEPTH,template,judge,accepted,layout,inject,nearest,compare,WIDTH


def generate(seed=1815,sigma=280.):
    rng=np.random.default_rng(seed)
    t=3418.55+np.arange(2487)*CAD
    n=len(t)
    z=np.arange(n)%36
    b=rng.normal(0.,sigma,n)
    x=.019*(z-17.5)+rng.normal(0.,.001,n)
    y=.18*x+rng.normal(0.,.001,n)
    p=1.e6+2300.*x+6000.*x**2+2100.*x**3+5600.*y
    return NS(epic='synthetic',channel=0,t=t,xy=np.column_stack([x,y]),flag=np.where(z==0,1048576,0),
        sap=p+b,sf=1.e6+60.*x+b+rng.normal(0.,50.,n),pdc=1.e6+b+rng.normal(0.,35.,n))


def old_veto():
    out=[]
    for label,f,t,k in [('C5 trigger',Path('findings/fill_check/verified/stamp.csv'),2365.2165038233,'TIME'),
        ('C18 rescaled brightening',FIRST/'external_comparison/audit/blocking_event.csv',3438.1601,'t')]:
        d=read(f)
        flag=d['SAP_QUALITY'if k=='TIME'else 'quality']
        j=int(np.argmin(abs(d[k].values-t)))
        g=d.iloc[j-WIDTH:j+WIDTH+1].copy()
        bad=flag.iloc[j-WIDTH:j+WIDTH+1]!=0
        out.append(dict(label=label,tc=t,n=len(g),n_bad=int(bad.sum()),
            bad_bits=' '.join(str(int(i))for i in flag.loc[bad[bad].index].values),
            good=not bad.any()))
        assert not out[-1]['good']
    emit(PLAN/'excluded_examples.csv',pd.DataFrame(out))
    print(out)


def run():
    a=generate()
    L=layout(a)
    print('Synthetic eligible',len(L.ix),L.mass)
    rows=[]
    for case,n,sg in [('null',850,0),('ingress',846,1),('inverse',846,-1),('reset',830,1)]:
        epoch=a.t[n]+.002
        m=inject(a,epoch,sg)
        u,q=judge(m,L)
        k=u[1][0];h=u[-1][0]
        rows.append(dict(case=case,truth=epoch,active=accepted(a)[n],hit=k['local'],inverse=h['local'],
             epoch=k['actual'],z=k['score'],sap=k['sap_z'],sf=k['sf_z'],contrast=k['contrast'],stat=k['stat'],anti=h['score']))
    f=pd.DataFrame(rows)
    print(f.round(3).to_string(index=False))
    assert list(f[f.hit].case)==['ingress']and list(f[f.inverse].case)==['inverse']
    emit(PLAN/'mock.csv',f)
    old_veto()


if __name__=='__main__':
    sys.addaudithook(offline)
    run()
