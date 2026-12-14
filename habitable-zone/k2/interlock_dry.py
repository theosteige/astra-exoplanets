"""End-to-end validation of software dependencies using artificial data, with no file reader."""
import numpy as np,pandas as pd
from types import SimpleNamespace as NS
from interlock_run import inject,signed,eligible
from deep_rehearsal import generate
from deep_kernel import build,fold
from deep_diagnostics import match
from compacts_status import subset
from interlock_history import R,emit
def realpath():
    # A compact artificial control tests the same injection and search API.
    rows=[]
    for style in ('positive','negative','none'):
        r,u,p,e,d=generate(style)
        mask=np.sin(u.t*2*np.pi/3.11)>.975
        a=NS(basic=u,clean=subset(u,~mask),strict=subset(u,~mask),marked=u.t[mask],audit={})
        t={6:build(a.clean)}
        records,grids=fold(t,r)
        for sign in (1,-1):
            samples=[v for v in records if v['sign']==sign and match(v,p,e,d)and eligible(v)]
            x=signed(a,r,t,samples[0])[0]if samples else {}
            rows.append(dict(case=style,sign=sign,rank=x.get('rank',0),legacy=x.get('legacy_pass',False),
                       robust=x.get('robust',False),finite=x.get('finite_pass',False),gates=x.get('n_usable',0)))
        if style=='none':
            injected=list(inject(r,u,a))
    q=pd.DataFrame(rows);b=pd.DataFrame(injected)
    assert len(q)==len(b)==6 and set(b.sign)=={-1,1}
    print(q.to_string(index=False),flush=True)
    print(b[['radius','sign','n_clean','matched','legacy_pass','robust','end_to_end']].to_string(index=False),flush=True)
    return q,b
if __name__=='__main__':
    t,u=realpath()
    emit(R/'dry.csv',t);emit(R/'dry_injections.csv',u)
