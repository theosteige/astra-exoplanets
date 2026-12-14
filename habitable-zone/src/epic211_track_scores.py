"""Replace the low-mass host term only. Keep the old likelihoods elsewhere."""
from unittest.mock import patch
from functools import lru_cache
import numpy as np
import pandas as pd
import epic211_track as t
import epic211_focal as fl
import epic211_pixel_odds as pix

def models():
    # Preserve the original components before any faint-host replacement.
    out={}
    for pipe,(case,shape)in pix.PIPES.items():
        r=fl.odds.old.evaluate(pipe,case,shape)
        out['reference',pipe]={**r,'case':case,'shape':shape}
    return out

def orbitbanks():
    p=t.D/'track_weights.csv.gz'
    assert fl.sha(p)=='6a7fb400c344baa4bbbcd179215ee17847a0b1755c5da1f998103f0540f5186d'
    tab=pd.read_csv(p)
    dist={}
    for (law,seed),f in tab.groupby(['law','seed']):
        rates={}
        for m,x in f.groupby('mode'):
            x=x.sort_values('index')
            np.testing.assert_allclose(x.mlo,fl.M[:-1])
            np.testing.assert_allclose(x.mhi,fl.M[1:])
            assert np.array_equal(x['index'],np.arange(40))
            assert x.n.sum()==16384
            rates[m]=x.rate.to_numpy()
        dist.setdefault(law,[]).append(rates)
    return dist

def run():
    rates=orbitbanks()
    rows=[]
    for law,b in rates.items():
        rows.extend(fl.summarize(law,b))
    print('Read seven standard pipeline or sensitivity variants',len(rows),flush=True)
    r=pd.DataFrame(rows)
    prior=pd.read_csv(fl.D/'results.csv.gz')
    cols=['law','pipeline','population']
    # Reproduce every older coupled estimate with signed positions but
    # without K2 and without replacing inner UKIRT flux by the centroid.
    for old,new in [('coupled','earlier_coupled'),('weak','earlier_weak')]:
        a=prior[prior.metric==old].set_index(cols).sort_index()
        b=r[r.metric==new].set_index(cols).sort_index()
        assert a.index.equals(b.index)
        for k in ['FPP','NFPP','STP','TP','odds','ge6','ge12','phot_mc','orbit_mc']:
            np.testing.assert_allclose(a[k],b[k],rtol=1.e-8,atol=1.e-13,equal_nan=True)
    print('Verified earlier weighted FPP, STP, NFPP, odds, tails and errors',flush=True)
    p=models()
    with patch.object(fl.odds,'grids',pix.pixel_grids),patch.object(fl.odds,'reference',lambda:p):
        fl.odds.spectra.cache_clear()
        for law in pix.LAWS:
            rows.extend(fl.summarize(law,rates[law]))
        fl.odds.spectra.cache_clear()
    a=pd.DataFrame(rows)
    assert not a.duplicated(cols+['metric']).any()
    assert a[['odds','FPP','NFPP','TP','STP','phot_mc']].notna().all().all()
    assert (a.NFPP<=a.FPP+1e-13).all()
    assert (a.FPP>=a.STP-1e-13).all()
    t.table('conditional.csv.gz',a)
    print((100*a.query("law=='a5' and population=='original' and pipeline in ['primary','flat','sff','pdc','horne','horne-flat']").pivot(index='metric',columns='pipeline',values='FPP')).round(4).to_string())
    s=a.query("metric in ['earlier_coupled','per_epoch','relaxed','no_k2','al_gap','al_gap_loose','no_images','completeness','relaxed_no_images'] and population in ['original','central','wide_bd','hybrid_max']")
    print('Maxima across all luminosity prescriptions and light curves, percent')
    print((100*s.groupby(['metric','population']).FPP.max().unstack()).round(4))
    t.table('stress.csv',s.sort_values('FPP',ascending=False).drop_duplicates(['metric','population','pipeline']).sort_values(['metric','population','pipeline']))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    run()

