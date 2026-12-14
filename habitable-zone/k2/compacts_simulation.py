"""Full signed search and injection on deterministic simulated cadence grids before receipt."""
import pandas as pd
import numpy as np
from types import SimpleNamespace as NS
from compacts_run import inject,accepted
from deep_rehearsal import generate
from deep_kernel import build,fold
from deep_diagnostics import match
from compacts_status import subset
from compacts_history import emit,R
from search import CAD
def simulate():
    test=[]
    for mode in ['positive','negative','none']:
        r,u,p,e,d=generate(mode);r.dur_h=1.815*r.r*(r.prg/r.mass)**(1./3.)
        mask=(np.sin(u.t*2*np.pi/3.11)>.975)
        a=NS(basic=u,clean=subset(u,~mask),strict=subset(u,~mask),marked=u.t[mask],audit={})
        t={6:build(a.clean)};records,grids=fold(t,r)
        for sign in (1,-1):
            matches=[v for v in records if v['sign']==sign and match(v,p,e,d)]
            z=accepted(t,r,matches[0],a)[0] if matches else {}
            test.append(dict(simulation=mode,sign=sign,rank=z.get('rank',0),screen=z.get('screen',False),
                profile=z.get('profile_pass',False),joint=z.get('pass_every',False),grids=len(grids)))
        if mode=='none':
            inj=list(inject(r,u,a));assert len(inj)==6
            print(pd.DataFrame(inj)[['radius','sign','n_clean','matched','screen','profile','end_to_end']].to_string(index=False))
    table=pd.DataFrame(test)
    print(table.to_string(index=False))
    assert table.joint.tolist()==[True,False,False,True,False,False]
    emit(R/'blind_mock.csv',table)
    emit(R/'noise_mock.csv',pd.DataFrame(inj))
if __name__=='__main__':simulate()
