"""Sensitivity to independently estimated large-planet occurrence on very faint hosts.

An external false-positive sensitivity test, not a standalone TRICERATOPS run.
The TP, PTP, stellar and field terms stay unchanged. Replace only the
hypothesis of a planet transiting a 0.060–0.100 solar mass companion.
"""
from functools import lru_cache
from pathlib import Path
import json,hashlib,sys
import numpy as np
import pandas as pd
from scipy.special import logsumexp
import epic211_late_odds as lc
V=lc.old.V
R=Path(__file__).resolve().parents[1]/'rates211'
MODEL={'low':'plausible_dens_ratio_lo','central':'plausible_dens_ratio_med',
        'high':'plausible_dens_ratio_hi','wide':'pess_tierB_planet_dens_ratio_vs_015',
        'wide_bd':'pess_tierB_with_bd_dens_ratio_vs_015','direct':'direct_tierA_ul_dens_ratio_vs_015'}
NORM=2.5+3./6.*(1.-.5**6)+2./128.*np.sqrt(6.)*(np.sqrt(20.)-np.sqrt(6.))
def table():
    meta=json.loads((R/'provenance/manifest.json').read_bytes())
    for row in meta['files']:
        assert hashlib.sha256((R/row['path']).read_bytes()).hexdigest()==row['sha256']
    a=pd.read_csv(R/'outputs/rate_envelope_bins.csv')
    np.testing.assert_allclose(a.r_lo,lc.BUCKET[:-1]);np.testing.assert_allclose(a.r_hi,lc.BUCKET[1:])
    assert a['tric_dens_ratio'].iloc[1]==1.
    return a

@lru_cache(None)
def alternatives():
    t=table()
    out={k:t[v].to_numpy(float)for k,v in MODEL.items()}
    # Unmeasured parts of the direct envelope are unknowable from data
    # alone. Display a hybrid test using the larger of the two finite
    # endpoints where both exist, never set an unknown upper limit to zero.
    direct=out.pop('direct')
    out['hybrid_max']=np.fmax(out['wide_bd'],direct)
    out['unit_to_12']=np.array(lc.BUCKET[:-1]<12,dtype=float)
    out['unit_to_16']=np.array(lc.BUCKET[:-1]<16,dtype=float)
    out['unit_to_20']=np.ones(len(lc.BUCKET)-1)
    assert all(np.isfinite(y).all()for y in out.values())
    return out

@lru_cache(None)
def unit_area(law,case,shape,mode):
    # Flat samples have density 1/19.5 per Earth radius. Divide the integrated
    # evidence by this density, then normalize to the target 1–2 R_E density.
    # This avoids replacing the sharp 3–6 R_E prior by a bin-mean factor.
    prior,noise=shape.split('_',1)
    assert prior in ['radius','flat']
    target=lc.grids('target')[case+'_'+shape]
    companion=lc.grids(law)[case+'_flat_'+noise]
    den=logsumexp(target[:,0])-np.log(len(target))
    weights=np.stack([a[mode].to_numpy() for a in lc.rates(law)])
    fac=19.5/NORM if prior=='radius'else 1.
    z=np.exp(companion[:,0]-den)*fac
    # Use each simulated orbit and its own brightness-dependent selection once.
    weighted=np.einsum('smr,km->skr',z,weights,optimize=True)
    value=weighted.mean(axis=(0,1))
    if prior=='flat':
        np.testing.assert_allclose(value,lc.report(law,case+'_'+shape,mode)[1].sum(axis=0),atol=1.e-12)
    return value,weighted

def threshold(row):
    """Allowed added odds relative to TP for a 1% total FPP."""
    baseline=lc.update(row,0.)
    x=(.01-baseline['FPP'])/(.99*baseline['TP']*row['boost'])
    if x>0.:np.testing.assert_allclose(lc.update(row,x)['FPP'],.01,atol=5.e-11)
    return x
def experiment(row,law,mode):
    shape=row['shape'];case=row['case']
    default,grid=lc.report(law,case+'_'+shape,mode)
    x,draws=unit_area(law,case,shape,mode)
    free=threshold(row)
    bg=lc.update(row,0.)
    fixed=dict(remaining_odds=free,non_ultra_fpp=bg['FPP'],default_odds=default['ultracool'],
               default_fpp=lc.update(row,default['ultracool'])['FPP'])
    perbin=[]
    for j,(lo,hi) in enumerate(zip(lc.BUCKET,lc.BUCKET[1:])):
        # Required density in one bin if the other bins take package rates.
        actual=grid.sum(axis=0)
        rest=actual.sum()-actual[j]
        limit=(free-rest)/x[j] if x[j]>0 else np.nan
        perbin.append(dict(lo=lo,hi=hi,unit_odds=x[j],original=actual[j],
                        density_to_threshold=limit))
    series=[]
    for name,ratios in alternatives().items():
        add=x@ratios
        w=draws@ratios
        assert np.isclose(w.mean(),add)
        o=w.mean(axis=0);s=w.mean(axis=1)
        new=lc.update(row,add)
        series.append(dict(model=name,**fixed,FPP=new['FPP'],NFPP=new['NFPP'],STP=new['STP'],
                    new_odds=add,odds_ge4=x[4:]@ratios[4:],odds_ge8=x[6:]@ratios[6:],
                    threshold_multiple=free/add if add>0. else np.nan,
                    orbit_se=o.std(ddof=1)/np.sqrt(o.size) if o.size>1 else np.nan,
                    numerator_se=s.std(ddof=1)/np.sqrt(s.size)))
    return series,perbin
def run():
    alt=alternatives()
    ref=lc.reference()
    tests={'reference':'strict','orbit_half':'half','orbit_window12':'red','orbit_imaging05':'imaging05',
           'sed_off':'off','field_miss25':'strict','bg2':'strict','no_eb_credit':'strict',
           'no_twin_sed':'strict','triple_ceiling':'strict','mix':'soft'}
    rows=[];bins=[]
    for (name,pipe),row in ref.items():
        if name not in tests:continue
        for law in ['a5','a1','a8','bright','faint','hot','cold','young']:
            shared=dict(test=name,pipeline=pipe,age_law=law,orbit=tests[name])
            a,b=experiment(row,law,tests[name])
            rows.extend({**shared,**r} for r in a);bins.extend({**shared,**r}for r in b)
    q=pd.DataFrame(rows)
    assert set(tests)==set(q.test)
    for name,data in [('rate_sensitivity',q),('rate_threshold',pd.DataFrame(bins))]:
        data.to_csv(lc.D/(name+'.csv.gz'),index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    print((100*q.query('test=="reference" and age_law=="a5"').pivot(
        columns='pipeline',index='model',values='FPP')).round(4).to_string())
    print((100*q.query('test=="reference" and pipeline=="primary"').pivot(
        columns='model',index='age_law',values='FPP')).round(4).to_string())
if __name__=='__main__':run()

