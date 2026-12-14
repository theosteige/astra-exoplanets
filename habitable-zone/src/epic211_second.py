"""Exploratory density information from the public single-event clock.

The 75.665-day period was estimated from these three events after the
26.67-day analysis. The shorter-period case and the earlier event are
separate. No score computed here is a holdout test or multiplicity boost.
"""
import epic211_faint_likelihood as f
from epic211_faint_likelihood import OBS,np,pd,Path,hashlib
import sys
ROOT=OBS.parent/'old_dip/three'
def data(case):
    z=ROOT/'FCOR_cadences.csv'
    g=ROOT/'FCOR_covariance.csv'
    assert hashlib.sha256(z.read_bytes()).hexdigest()=='09e7581eaed527ac94f2d5e328953bb9b1a25221813d917f9206f4a9ef08241e'
    assert hashlib.sha256(g.read_bytes()).hexdigest()=='101adb14525d326814fb6c3b1ab956ae6753ae7961fb92e3c77a21132a93ce23'
    a=pd.read_csv(z)
    core=a[a.wing==0].reset_index(drop=True)
    assert len(core)==33 and set(core.cycle)=={0,13,15}
    if case=='nosurge':core=core[core.suspect_156263==0].reset_index(drop=True)
    mat=pd.read_csv(g).pivot(index='cadence_i',columns='cadence_j',
                             values='stress_cov_ppm2' if case=='weather'else 'cov_ppm2')
    C=mat.loc[core.cadence,core.cadence].fillna(0.).to_numpy()
    W=np.linalg.inv(np.linalg.cholesky(C)).T
    np.testing.assert_allclose(W.T@C@W,np.eye(len(core)),atol=1.e-10)
    return core.dt_d.to_numpy(),core.residual_ppm.to_numpy(),W,75.66545196144352,.02043359821692,dict(
        shape=core['shape'].to_numpy(),cycle=core.cycle.to_numpy(),cov=C)
def metrics(obs,y):
    _,a,W,_,_,ext=obs
    dev=(a-(y-1.)*1.e6)@W
    chi=.5*np.sum(dev*dev,axis=1)
    q={'base':-chi,'mild':-chi/1.25**2,'noise':-chi/1.5**2,
       'tail5':-3.*np.sum(np.log1p(dev**2/5.),axis=1)}
    for i in (0,13,15):q['drop'+str(i)]=-.5*np.sum(dev[:,ext['cycle']!=i]**2,axis=1)
    return q
if __name__=='__main__':
    f.preflight()
    f.data=data;f.statistics=metrics
    for case in sys.argv[1].split(','):
        assert case in ('old75','weather','nosurge')
        for key in ('target','normal','ultra'):
            # This is a separate estimate. Its seeds need not be independent
            # of the first analysis for comparisons of their conditional odds.
            f.run(case,key,'mam',int(sys.argv[2]),int(sys.argv[3]))
