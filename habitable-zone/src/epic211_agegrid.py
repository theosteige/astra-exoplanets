"""Extend the existing position and color calculation to the stellar age grid.

Run separate models on the same simulations, leaving all native outputs and
earlier evidence files intact. Cross-check the exact a5 reference result.
"""
import numpy as np
import pandas as pd
from unittest.mock import patch
import sys
import epic211_neowise as nw
from epic211_neowise import eg,fl,ts,t
D=nw.D.parent/'agegrid'
MORE=['a2','a3','a10','young','bright','faint']
ALL=['young','a1','a2','a3','a5','a8','a10','hot','cold','bright','faint']
def extend(laws):
    nw.check()
    D.mkdir(exist_ok=True)
    for law in laws:
        rates=[];info=[]
        for seed in eg.SEEDS:
            with patch.object(eg,'measures',lambda p:nw.measure(p,law)):
                v,i=eg.runset(law,seed,eg.NEXP)
            assert np.isfinite(v.filter(regex='^m[0-9]+$').to_numpy()).all()
            if law=='a5':
                a=pd.read_csv(nw.D/'a5_weight.csv.gz')
                pd.testing.assert_frame_equal(a[a.seed==seed].reset_index(drop=True),v,
                    check_dtype=False,atol=1.e-14,rtol=1.e-9)
            info.append(i);rates.append(v);print(law,seed,'complete',flush=True)
        if law!='a5':
            for name,frames in [('weight',rates),('info',info)]:
                t.table('../agegrid/'+law+'_'+name+'.csv.gz',pd.concat(frames,ignore_index=True))

def combine():
    rows=[]
    pixels=ts.models()
    for law in ALL:
        path=D if law in MORE else nw.D
        a=pd.read_csv(path/(law+'_weight.csv.gz'))
        assert set(a.seed)==set(eg.SEEDS) and len(a)==15*len(eg.SEEDS)
        assert set(a.law)=={law} and not a.duplicated(['model','seed']).any()
        z=[{key:v.filter(regex='^m[0-9]+$').to_numpy(float)for key,v in b.set_index('model').iterrows()}
              for seed,b in a.groupby('seed')]
        fl.odds.spectra.cache_clear()
        rows.extend(fl.summarize(law,z))
        with patch.object(fl.odds,'grids',ts.pix.pixel_grids),patch.object(fl.odds,'reference',lambda:pixels):
            fl.odds.spectra.cache_clear()
            rows.extend(fl.summarize(law,z))
        fl.odds.spectra.cache_clear()
    scores=pd.DataFrame(rows)
    keys=['law','pipeline','metric','population']
    assert len(scores)==len(ALL)*17*15*8 and not scores.duplicated(keys).any()
    old=pd.read_csv(nw.D/'scores.csv.gz').set_index(keys).sort_index()
    same=scores[scores.law.isin(eg.LAWS)].set_index(keys).sort_index()
    pd.testing.assert_frame_equal(old,same,check_dtype=False,atol=2.e-13,rtol=1.e-9)
    t.table('../agegrid/scores.csv.gz',scores)
    print('Verified overlapping grids',len(same),'rows, total',len(scores))
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='combine':combine()
    else:extend(sys.argv[1:])
