"""No observations. Deterministic injected events and matching signed challenges."""
from types import SimpleNamespace as NS
from pathlib import Path
import numpy as np,pandas as pd
from interlock_score import evidence,score_fixed,build,CAD,template
from deep_rehearsal import generate
from deep_kernel import fold
from deep_diagnostics import match
from compacts_status import subset
from block19_catalog import emit
from search import phase
P=Path('tmp/interlock')
def exercise():
    r,u,p,e,d=generate('none')
    out=[]
    x=phase(u.t,p,e)
    plate=3100.*template(u.t,p,e,d,CAD)
    impulse=(abs(x)<.5*CAD)*3100.*.865*d/CAD
    j=np.rint((u.t-e)/p)
    for model,loss in [('coherent',plate),('single',plate*(j==3)*3.),
        ('spikes',impulse),('blank',np.zeros(len(x))),('band',plate),('tenfold',6800.*np.cos(20.*np.pi*x/p))]:
        masked=abs(x)<(d+CAD)*.5 if model=='band'else abs(x+1.1)<.06
        for sign in (1,-1):
            raw=NS(**{**vars(u),'f':sign*(u.f-loss),'s':sign*(u.s-.89*loss)})
            y=NS(basic=raw,clean=subset(raw,~masked),strict=subset(raw,~masked),marked=u.t[masked])
            streams={6:build(y.clean)}
            for target in (1,-1):
                v=dict(period=p,epoch=e,duration=d,sign=target*sign,duration_ratio=d*24./r.dur_h/(p/r.prg)**(1./3.))
                result,*rest=score_fixed(y,r,streams,v)
                out.append(dict(simulation=model,input_sign=sign,test_sign=target*sign,aligned=target==1,**result))
    f=pd.DataFrame(out)
    assert len(f)==24
    g=f[(f.simulation=='coherent')&f.aligned]
    assert g.robust.all()and f.robust.sum()==2
    for _,h in f.groupby(['simulation','aligned']):
        a,b=h.iloc[0],h.iloc[1]
        for k in ('shape_z','shape_wing','ln_impulse','ln_pulses','basic_z','strict_z','ln_common','ln_less','ln_repeat','ln_mirror'):
            assert np.isclose(a[k],b[k],equal_nan=True,atol=.00001),(k,a[k],b[k])
    print(f[f.aligned&(f.input_sign==1)][['simulation','repeat_n','ln_common','ln_less','ln_repeat','shape_z','ln_impulse','legacy_pass','robust']].round(3).to_string(index=False))
    return f
if __name__=='__main__':
    x=exercise()
    if '--write'in __import__('sys').argv:emit(P/'synthetic.csv',x)
