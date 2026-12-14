"""Synthetic checks of end-to-end diagnostics. No observed exposures."""
from types import SimpleNamespace as NS
from deep_run import probe,inject
from deep_kernel import CAD,build,fold,template
from deep_diagnostics import events,summary
from deep_catalog import R
from block19_catalog import emit
import numpy as np,pandas as pd

def generate(style):
    r=NS(epic=0,role='discovery',train=(6,),r=.241,mass=.222,prv=10.,prg=14.2,pmg=43.,pem=46.5,lum=.0052)
    p,e,d=12.1391,2389.384,.088
    if style=='fast_harmonic':
        p,e,d=3.8572954,2389.384,.045924
        r.r=.121;r.mass=.097;r.prv=3.64;r.prg=5.2;r.pmg=14.10;r.pem=15.65
    r.dur_h=1.815*r.r*(r.prg/r.mass)**(1./3.)
    rng=np.random.default_rng(75841983)
    t=2386.+np.arange(3750)*CAD
    t=t[(rng.random(len(t))>.028)&(abs(t-2421.)>1.1)]
    q=np.zeros(len(t),int)
    noise=rng.normal(size=len(t))*620.
    # The sinusoid is phase aligned to the test, varies ten times per trial.
    if 'harmonic'in style:loss=7800.*np.cos(2.*np.pi*(t-e)*10./p)
    elif style=='none':loss=np.zeros(len(t))
    else:loss=3100.*template(t,p,e,d,CAD)*(1 if style=='positive'else -1)
    f=noise-loss+500.*rng.normal(size=len(t))
    s=noise-loss+690.*rng.normal(size=len(t))
    return r,NS(t=t,f=f,s=s,c=6,e=0,flag=q,reset=np.array([])),p,e,d

def main():
    tests=[]
    for style in ('positive','negative','harmonic','fast_harmonic','none'):
        r,u,p,e,d=generate(style); a=build(u)
        v=dict(period=p,epoch=e,duration=d,sign=-1 if style=='negative'else 1,duration_ratio=1.)
        result,points,peaks,alt=probe({6:a},r,v)
        tests.append(dict(style=style,**result))
        print(style,result['screen'],round(result['combined'],2),round(result['near_power'],2),result['divisor'],flush=True)
        if style=='none':
            q=list(inject({6:u},r,2));assert len(q)==2
            emit(R/'mock_injection.csv',pd.DataFrame(q))
    assert [a['screen']for a in tests]==[True,True,False,False,False]
    emit(R/'mock_diagnostics.csv',pd.DataFrame(tests))
if __name__=='__main__':main()
