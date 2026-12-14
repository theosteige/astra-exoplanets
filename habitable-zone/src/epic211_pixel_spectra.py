"""Apply the target and alternate-host tests to independent pixel reductions.

The reductions are alternative estimates from the same photons. Their likelihoods
are never multiplied. The three covariance variants use only withheld core
cadences and retain the simultaneous fitted baseline uncertainty.
"""
import sys,time
from functools import lru_cache
from unittest.mock import patch
import numpy as np
import pandas as pd
import epic211_faint_likelihood as f
import epic211_late_spectra as late
import epic211_horne as h

OUT=late.OUT.parent/'pixel_grid'
SCALAR=['horne','sap8','pos','horne-no0','horne-no01','horne-no38']
COV=['horne-cov','sap8-cov','pos-cov']

@lru_cache(None)
def obs(case):
    stem=case.removesuffix('-cov')
    _,kw=h.setup(stem)
    p,ex=kw['P_orb'],kw['exptime']
    if case==stem:return kw['time'],kw['flux_0'],kw['flux_err_0'],p,ex,None
    key={'horne':'primary_horne','sap8':'companion_sap','pos':'ablation_pos_nopld'}[stem]
    frame=pd.read_csv(h.EXP/f'triceratops_{key}.csv')
    c=frame[(frame.retained==1)&(frame.wing==0)].copy().reset_index(drop=True)
    assert c.cadenceno.is_unique and c.cycle.nunique()==8
    raw=pd.read_csv(h.EXP/f'triceratops_{key}_cov_core.csv')
    q=raw.pivot(index='cadenceno_i',columns='cadenceno_j',values='cov_ppm2')
    assert set(q.index)==set(q.columns)==set(c.cadenceno)
    a=q.loc[c.cadenceno,c.cadenceno].to_numpy()
    pairs=np.equal.outer(c.cycle.to_numpy(),c.cycle.to_numpy())
    # The export stores only the upper triangle of each event.
    assert np.array_equal(np.isfinite(a),np.triu(pairs))
    a=np.where(np.isfinite(a),a,a.T)
    assert np.isfinite(a[pairs]).all()
    a=np.nan_to_num(a)
    assert not np.any(a[~pairs])
    np.testing.assert_allclose(a,a.T,atol=1.e-8)
    w=np.linalg.inv(np.linalg.cholesky(a)).T
    np.testing.assert_allclose(w.T@a@w,np.eye(len(c)),atol=1.e-9)
    np.testing.assert_allclose(c.residual_ppm,(c.flux-1.)*1.e6,atol=1.e-6)
    extra=dict(shape=c.template_ref.to_numpy(),cycle=c.cycle.to_numpy(),cov=a)
    return c.time_d.to_numpy(),c.residual_ppm.to_numpy(),w,p,ex,extra

def test():
    f.preflight()
    for case in SCALAR+COV:
        item=obs(case)
        print(case,len(item[0]),item[3],item[4],flush=True)
    previous={k:f.data(k) for k in ['primary','sff','pdc','measured']}
    truth,err=late.evidence(previous,'a5',5238700,16)
    with np.load(late.OUT/'grid_a5_16.npz') as saved:
        assert saved['clipped'][0]==err==0
        for key,v in truth.items():
            np.testing.assert_allclose(saved[key][0],v,rtol=0.,atol=1.e-8)
    print('reproduced the pre-existing low-mass model',len(truth),flush=True)

def regular():
    f.preflight()
    with patch.object(f,'data',obs):
        for case in SCALAR+COV:
            for group in ['target','normal','ultra']:
                f.run(case,group,'mam',16,12)

def ultracool(laws):
    f.preflight()
    OUT.mkdir(exist_ok=True)
    # Primary here just specifies the reference cadence for one integration.
    entries={('primary' if k=='horne' else k):obs(k) for k in SCALAR+COV}
    start=time.monotonic()
    for law in laws:
        dest=OUT/f'grid_{law}_16.npz'
        seeds=np.arange(5238700,5238712)+1000*(law=='target')
        if dest.exists():
            with np.load(dest)as d:
                assert np.array_equal(d['seeds'],seeds)
                for k in SCALAR+COV:assert k+'_radius_base' in d
            continue
        bykey={};checks=[]
        for s in seeds:
            each,err=late.evidence(entries,law,int(s),16)
            assert err==0
            checks.append(err)
            for k,v in each.items():
                key=k.replace('primary_','horne_',1)
                bykey.setdefault(key,[]).append(v)
            print(law,s,round(time.monotonic()-start,1),flush=True)
        np.savez_compressed(dest,**{k:np.stack(v) for k,v in bykey.items()},
            seeds=seeds,size=65536,mass=late.MASS,radius=late.BUCKET,clipped=checks)

if __name__=='__main__':
    if sys.argv[1]=='test':test()
    elif sys.argv[1]=='regular':regular()
    elif sys.argv[1]=='late':ultracool(sys.argv[2].split(','))
    else:raise ValueError('test, regular or late required')

