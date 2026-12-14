"""Detector masks and exact sign checks on artificial inputs before opening."""
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from compacts_profile import challenge
from compacts_status import subset,OPT
from deep_rehearsal import generate
from deep_kernel import template,CAD
from search import phase
from compacts_history import R,emit
def exercise():
    r,u,p,e,d=generate('none');out=[]
    x=phase(u.t,p,e)
    plate=3100.*template(u.t,p,e,d,CAD)
    impulse=(abs(x)<.5*CAD)*3100.*.865*d/CAD
    for model,loss in [('pulse',plate),('impulse',impulse),('blank',np.zeros(len(x))),('flagged',plate)]:
        masked=abs(x)<(d+CAD)*.5 if model=='flagged'else abs(x+1.1)<.06
        for sign in (1,-1):
            g=NS(**{**vars(u),'f':sign*(u.f-loss),'s':sign*(u.s-.89*loss)})
            sample=NS(basic=g,clean=subset(g,~masked),strict=subset(g,~masked),marked=u.t[masked])
            for target in (1,-1):
                q=dict(period=p,epoch=e,duration=d,sign=target*sign)
                result,ev=challenge(sample,q)
                out.append(dict(simulation=model,input_sign=sign,test_sign=target*sign,aligned=target==1,**result))
    f=pd.DataFrame(out)
    assert len(f)==16
    g=f[(f.simulation=='pulse')&f.aligned]
    assert g.profile_pass.all()and f.profile_pass.sum()==2
    for _,h in f.groupby(['simulation','aligned']):
        a,b=h.iloc[0],h.iloc[1]
        for k in ('shape_z','shape_wing','ln_impulse','ln_pulses','basic_z','strict_z'):
            assert np.isclose(a[k],b[k],equal_nan=True,atol=.00001),(k,a[k],b[k])
    print(f[f.aligned&(f.input_sign==1)][['simulation','shape_n','shape_z','shape_wing','ln_impulse','ln_pulses','profile_pass']].round(3).to_string(index=False))
    return f
if __name__=='__main__':
    f=exercise();emit(R/'synthetic.csv',f)
