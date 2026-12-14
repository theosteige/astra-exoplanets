"""Sensitivity tests on the same-period, single-eclipse *alternative* model.

All three factors in each product must belong to one orbit. Gaia AF centroids
and RVS wavelengths use distinct photons but share many transit identifiers.
This study includes single-modality ablations and partial dependence scenarios.
No static-template or SED score is used, only velocity modulation for each
specific two-component RVS template. None of this replaces a native FPP.
"""
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from epic211_sb_report import D,W,post,odds,lmean

KEYS=['group','seed','sample']
S=post.TOP/'rvsgrid211/results'
B=D/'paired'
def samples():
    a=post.posterior()
    for path in [W/'values_al.parquet',S/'values_rvsgrid.parquet']:
        b=pd.read_parquet(path)
        assert len(a)==len(b)==267022
        a=a.merge(b,on=KEYS,how='left',validate='one_to_one')
    assert not a.isna().any(axis=None) and not a.edge_any.any()
    return a

def refs():
    z=pd.concat([pd.read_csv(p)for p in sorted(D.glob('*_16_5728.csv'))],ignore_index=True)
    assert (z.N==65536).all() and not z.duplicated(['case','seed','model']).any()
    for case,sub in z.groupby('case',sort=True):
        def vals(m):
            p=sub[sub.model==m].sort_values('seed')
            assert np.array_equal(p.seed,np.arange(5728,5736))
            return p.lnZ.to_numpy()
        yield case,vals('tpflat'if'flat'in case else'tp'),vals('singleall')

def run():
    z=samples()
    check=pd.read_csv(S/'summary_26d_all_reductions.csv').set_index(['case','model'])
    rows=[]
    for case,tp,phot in refs():
        x=z['lw_'+case].to_numpy()
        ok=np.isfinite(x)
        a=z[ok];x=x[ok]
        ids=a.seed.to_numpy()
        ix=[ids==s for s in range(5728,5736)]
        def batch(xx):return np.array([logsumexp(xx[j])for j in ix])-np.log(65536.)
        pre=batch(x)
        np.testing.assert_allclose(pre,phot,atol=1.0001e-5,rtol=0.)
        for model in a.columns:
            if not ('_dyn' in model or model=='cons_adv_prof'):continue
            y=a[model].to_numpy()
            ss=batch(x+y)
            cr=check.loc[case,model]
            np.testing.assert_allclose(odds(ss,pre)[:2],[cr.cond_lr,cr.cond_se],rtol=5.e-6,atol=2.e-9)
            models=['base'] if model.startswith('pbase_')else['blend','weak','band']
            for af in models:
                al=a['al_'+af].to_numpy()
                for category,add in [('phot',0.),('af',al),('rv',y),('both',al+y),
                          ('half',.5*(al+y)),('upper',np.maximum(0.,np.maximum(al,y)))]:
                    xx=x+add
                    s=batch(xx)
                    r,err,lo,hi=odds(s,tp)
                    k,se,_,_=odds(s,phot)
                    w=np.exp(xx-logsumexp(xx))
                    rows.append(dict(case=case,model=model,astrometry=af,terms=category,
                          lnZ=lmean(s),ratio=r,se=err,loo_min=lo,loo_max=hi,
                          conditional=k,conditional_se=se,captured=odds(pre,phot)[0],
                          max_weight=w.max(),ess=1./np.sum(w*w),
                          q_mean=w@a.q.to_numpy(),e_mean=w@a.e.to_numpy(),
                          sec_geom=w@(a.b2<1+a.k).to_numpy(),
                          rv_given_af=odds(s,batch(x+al))[0],
                          covariance_factor=k/(cr.cond_lr*odds(batch(x+al),pre)[0])if category=='both' else np.nan))
    d=pd.DataFrame(rows)
    assert d.case.nunique()==17
    B.mkdir(exist_ok=True)
    d.to_csv(B/'orbital_ratios.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
    print(len(d),d.model.unique(),flush=True)
if __name__=='__main__':run()
