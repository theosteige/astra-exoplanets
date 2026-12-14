"""Count both signs on an original and eight additional artificial blank field pairs."""
from twovisit_mock import mock
from twovisit_catalog import R,emit
from twovisit_run import diagnose
from deep_run import eligible
from deep_kernel import build,fold
import pandas as pd,numpy as np,time

def launch():
    start=time.monotonic();d=[];summary=[]
    for seed in range(75841983,75841992):
        r,a,q=mock('blank',1,seed)
        g={c:build(b.clean)for c,b in a.items()}
        hits,grids=fold(g,r)
        for sign in (1,-1):
            chosen=[v for v in hits if v['sign']==sign and eligible(v)]
            tested=[]
            for h in chosen:
                k=diagnose(g,r,h,a)[0]
                keep=('rank','period','epoch','duration','rating','protected_z','combined','R','flux','screen','shape_z','shape_wing',
                     'shape_n','ln_pulses','profile5_z','profile18_z','profile_pass','pass_every')
                tested.append(dict(seed=seed,sign=sign,**{k0:k.get(k0,np.nan)for k0 in keep}))
            d.extend(tested)
            n=sum(v['pass_every']for v in tested)
            item=dict(seed=seed,reused=seed==75841983,sign=sign,retained=sum(v['sign']==sign for v in hits),
                tried=len(tested),joint=n,broad=sum(v['screen']for v in tested),max_score=max((v['combined']for v in tested),default=np.nan))
            if seed==75841983:assert n==int(sign==1)
            summary.append(item)
            print(seed,sign,len(tested),n,round(item['max_score'],3),round(time.monotonic()-start,2),flush=True)
    emit(R/'background_trials.csv',pd.DataFrame(d));emit(R/'background.csv',pd.DataFrame(summary))
if __name__=='__main__':launch()
