"""Apply the same signed optical test to previously generated bound orbits.

No sky background information enters the bound population, and the original
conditional odds and native package outputs remain separate. Recompute the
full trajectories to avoid treating the listed contrast curve as an orbital
semimajor axis cutoff.
"""
import sys
from unittest.mock import patch
import numpy as np
import pandas as pd
import epic211_field_motion as motion
import epic211_track_ensemble as ego
from epic211_track_ensemble import ts,af,fl,t
D=motion.D
original=ego.measures
def measures(block):
    b,meta=original(block)
    x,y=af.mo.xy(block,np.array([motion.EARLY-motion.T0]))
    ex,ny=x[:,0]*.001,y[:,0]*.001
    di=block.di.to_numpy()
    v,g=motion.cf_stats(ex,ny)
    norm=motion.cf_lr(v,g,di)
    noise=motion.cf_lr(v,g,di+.25,width=1.5,nu=3.)
    raw=b['no_images']
    relaxed=b['relaxed_no_images']
    # Remove the existing photographic veto, then apply the signed
    # observation. The remaining K-band assessment still uses its own
    # date and measured position. No exclusion beyond the calibrated map.
    # The original lower-step i-band limits have measured support out to
    # 15". Use only one summary of the same image at any given separation.
    radius=np.hypot(ex,ny)
    inner=(radius>=.35)&(radius<=2.35)
    assert np.max(ego.limits()[1].index)==15.
    assert np.all((g>0.)==inner)
    outer=b['no_gaia_images']
    weak_outer=b['relaxed']
    return dict(old=b['no_gaia_images'],old_relaxed=b['relaxed'],no_cf=raw,
        signed=raw*norm,weak_cf=raw*noise,signed_relaxed=relaxed*norm,
        weak_relaxed=relaxed*noise,cf10=raw*(.1+.9*norm),
        splice=np.where(inner,raw*norm,outer),
        splice_weak=np.where(inner,raw*noise,outer),
        splice_relaxed=np.where(inner,relaxed*noise,weak_outer),
        splice10=np.where(inner,raw*norm,.9*outer+.1*raw),
        splice10_weak=np.where(inner,raw*noise,.9*outer+.1*raw),
        splice10_relaxed=np.where(inner,relaxed*noise,.9*weak_outer+.1*relaxed),
        outer_only=np.where(inner,raw,outer),
        outer_only_weak=np.where(inner,relaxed,weak_outer),
        outside=raw*((np.hypot(ex,ny)>2.35)|(np.hypot(ex,ny)<.35))),meta
def simulate(law):
    a=[];b=[]
    saved=pd.read_csv(ego.D/(law+'_weight.csv.gz'))
    with patch.object(ego,'measures',measures):
        for seed in ego.SEEDS:
            x,z=ego.runset(law,seed,ego.NEXP)
            old=saved[saved.seed==seed].set_index('model')
            now=x.set_index('model')
            cols=[f'm{i:02d}' for i in range(40)]
            for here,then in [('old','no_gaia_images'),('old_relaxed','relaxed'),('no_cf','no_images')]:
                np.testing.assert_allclose(old.loc[then,cols].to_numpy(float),now.loc[here,cols].to_numpy(float),atol=1e-15,rtol=1e-9)
            print(law,seed,'original three response rates exact',flush=True)
            a.append(x);b.append(z)
    existing={'old','old_relaxed','no_cf','signed','weak_cf','signed_relaxed','weak_relaxed','cf10','outside'}
    for kind,items in [('weight',a),('info',b)]:
        u=pd.concat(items,ignore_index=True)
        for name,include in [('bound',u.model.isin(existing)),('splice',~u.model.isin(existing))]:
            t.table('../field_motion/'+name+'_'+law+'_'+kind+'.csv.gz',u[include].reset_index(drop=True))
def analyze(laws):
    data=[]
    pixels=ts.models()
    for law in laws:
        u=pd.concat([pd.read_csv(D/(kind+'_'+law+'_weight.csv.gz')) for kind in ('bound','splice')])
        d=[]
        for seed,f in u.groupby('seed'):
            assert f.model.is_unique and seed in ego.SEEDS
            d.append({m:r.filter(regex='^m[0-9]+$').to_numpy(float) for m,r in f.set_index('model').iterrows()})
        assert len(d)==len(ego.SEEDS)
        fl.odds.spectra.cache_clear()
        data.extend(fl.summarize(law,d))
        with patch.object(fl.odds,'grids',ts.pix.pixel_grids),patch.object(fl.odds,'reference',lambda:pixels):
            fl.odds.spectra.cache_clear()
            data.extend(fl.summarize(law,d))
        fl.odds.spectra.cache_clear()
    df=pd.DataFrame(data)
    baseline=pd.read_csv(ego.D/'scores.csv.gz')
    k=['law','pipeline','population','metric']
    ref=df[df.metric.isin(['old','old_relaxed','no_cf'])].copy()
    ref['metric']=ref.metric.map({'old':'no_gaia_images','old_relaxed':'relaxed','no_cf':'no_images'})
    z=ref.merge(baseline,on=k,validate='one_to_one')
    assert len(z)==len(ref)
    np.testing.assert_allclose(z.FPP_x,z.FPP_y,atol=5.e-12,rtol=1.e-9)
    print((100*df.query("law=='a5' and population=='original' and metric in ['old','signed','weak_cf','no_cf'] and pipeline in ['primary','horne','flat','horne-flat','pdc']").pivot(index='pipeline',columns='metric',values='FPP')).round(4).to_string())
    if laws==ego.LAWS:
        section=df.metric.str.startswith(('splice','outer_only'))
        t.table('../field_motion/bound_scores.csv.gz',df[~section].reset_index(drop=True))
        t.table('../field_motion/splice_scores.csv.gz',df[section].reset_index(drop=True))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    motion.verify()
    laws=sys.argv[2:] or ego.LAWS
    if sys.argv[1] in ['simulate','all']:
        for law in laws:simulate(law)
    if sys.argv[1] in ['analyze','all']:analyze(laws)
