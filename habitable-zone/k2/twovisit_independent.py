"""Eight unseen synthetic blocks, each with the same noise for blank and both injected signs."""
from twovisit_catalog import R,emit
from twovisit_mock import mock
from twovisit_run import diagnose,acceptable
from compacts_run import add
from deep_run import eligible
from deep_diagnostics import match
from deep_kernel import fold,build
import pandas as pd,numpy as np,time
from pathlib import Path
from acquire import sha
def main(save):
    start=time.monotonic();d=[];tot=[]
    for seed in range(86430510,86430518):
        r,a,q=mock('blank',1,seed)
        p,e,t=[q[k]for k in ('period','epoch','duration')]
        assert acceptable(a,r)
        for sg in (0,1,-1):
            amp=1900.*sg
            b={c:add(s,p,e,t,amp)for c,s in a.items()}
            g={c:build(v.clean)for c,v in b.items()}
            hits,_=fold(g,r)
            tested=[]
            for h in hits:
                if not eligible(h):continue
                k=diagnose(g,r,h,b)[0]
                keep=('rank','sign','period','epoch','duration','rating','protected_z','combined','R','flux','screen','shape_z','shape_wing',
                 'shape_n','ln_pulses','profile5_z','profile18_z','profile_pass','pass_every','strict_triage')
                tested.append(dict(seed=seed,sg=sg,delta=amp,matching=bool(sg==h['sign']and match(h,p,e,t)),**{k0:k.get(k0,np.nan)for k0 in keep}))
            d.extend(tested)
            for sign in (1,-1):
                sub=[q for q in tested if q['sign']==sign]
                row=dict(seed=seed,sg=sg,delta=amp,sign=sign,attempted=len(sub),matched=any(q['matching']for q in sub),
                       matched_original=any(q['matching']and q['pass_every']for q in sub),
                       matched_strict=any(q['matching']and q['strict_triage']for q in sub),
                       any_original=any(q['pass_every']for q in sub),any_strict=any(q['strict_triage']for q in sub))
                tot.append(row)
            print(seed,sg,len(tested),int(any(q['matching']and q['strict_triage']for q in tested)),round(time.monotonic()-start,2),flush=True)
    res=pd.DataFrame(tot)
    if save:
        emit(R/'independent.csv',res);emit(R/'independent_trials.csv',pd.DataFrame(d))
    print(res.groupby(['sg','sign'])[['matched','matched_original','matched_strict','any_original','any_strict']].sum())
if __name__=='__main__':main(True)
