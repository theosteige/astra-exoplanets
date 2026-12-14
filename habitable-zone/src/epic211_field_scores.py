"""Integrate target-relative background host odds with moving sky positions.

Weight unreduced TRICERATOPS photon draws by the empirical sky response
in square arcsec, before summing or normalizing. This is a sensitivity study.
"""
import sys
import numpy as np
import pandas as pd
from scipy.special import logsumexp
import epic211_field_motion as fm
import epic211_track_scores as ts
D=fm.D
KEYS=['BTP','BEB','BEBx2P']
def alternatives():
    sky=[]
    for i,seed in enumerate(fm.SEEDS):
        with np.load(D/f'sky_{i}.npz')as f:
            assert f['seed'].item()==seed
            np.testing.assert_allclose(f['dt'],fm.DELTA_T)
            np.testing.assert_allclose(f['dk'],fm.K_EDGES)
            sky.append(f['area'])
    x=np.stack(sky)
    d={name:x[:,:,i,:] for i,name in enumerate(fm.MODE)}
    for kind,outer in [('fixed',22),('comoving',22),('normal',22),('nopi',22),('empirical',26),('empirical',30)]:
        with np.load(D/f'sky_{kind}_{outer}.npz')as f:
            d[f'{kind}_{outer}']=f['area'][:,0,:][None,:,:]
    return d

def subtract(terms,old,ens):
    # FPP and TP are *original* values of the chosen population model.
    delta=terms['total']-old
    v=delta*ens.TP
    f=(ens.FPP+v)/(1.+v)
    fbg=terms['total']*ens.TP/(1.+v)
    maxdelta=(.01-ens.FPP)/(.99*ens.TP)
    assert np.all((f>=fbg-1.e-12)&(f<1.))
    return dict(adjusted=f,bg=fbg,field_allowance=maxdelta+old)

def integrate(pipe,old,a,coloured):
    stem=fm.bk.D.parent/'field'/f'{pipe}_200000_2001'
    df=pd.read_csv(stem.with_suffix('.csv')).iloc[:16]
    assert np.array_equal(df.seed,np.arange(2001,2017))
    denom=logsumexp(df.TP)
    ref=pd.read_csv(stem.parent/'effective_area.csv').main.to_numpy()
    q=dict(np.load(stem.with_suffix('.npz')))
    base={}
    rows=[]
    if coloured:
        g=pd.read_csv(D/f'grid_{pipe}.csv.gz')
        assert np.array_equal(np.sort(g.seed.unique()),df.seed)
    for key in KEYS:
        native=q[key][:16]
        base[key]=np.exp(logsumexp(native+np.log(ref))-denom)
        np.testing.assert_allclose(base[key]*old['TP'],old[key],atol=1.e-13,rtol=5.e-9)
        if coloured:
            u=g[g.term==key]
            seed=u.seed.to_numpy()-2001
            dm=u.t.to_numpy()
            kk=u.k.to_numpy()
            alt=u.omit.to_numpy()
            score=u.weight.to_numpy()
            check=np.full_like(native,-np.inf)
            np.logaddexp.at(check,(seed,dm),score)
            np.testing.assert_allclose(check,native,atol=1.e-7,rtol=0.)
        else:
            seed,dm=np.nonzero(np.isfinite(native))
            score=native[seed,dm];kk=alt=np.full_like(dm,25)
        # A bin spans [q/5,(q+1)/5). Use the faint edge, within the
        # measured domain only. Outside it the K-band LR is unity.
        def kbin(q):return np.where((q>=8)&(q<25),q-7,len(fm.K_EDGES))
        idx=kbin(kk)
        shift=kbin(alt)
        assert np.all((idx>=0)&(idx<=len(fm.K_EDGES)))
        for model,X in a.items():
            choose=[(model,idx)]
            if model=='main' and coloured:
                choose.extend([('omit_eb_light',shift),('no_ir_image',np.full_like(idx,len(fm.K_EDGES)))])
            for option,k in choose:
                y=X[:,dm,k]*np.exp(score-denom)
                w=y.mean(axis=0)
                per_sky=y.sum(axis=1)
                term=w.sum()
                leave=(term-np.bincount(seed,weights=w,minlength=16))/(1.-np.exp(df.TP.to_numpy()-denom))
                jk=np.std(leave)*np.sqrt(15.)
                skyerr=np.std(per_sky,ddof=1)/np.sqrt(len(X))if len(X)>1 else np.nan
                rows.append(dict(pipeline=pipe,term=key,scenario=option,old=base[key],
                     ratio=term,jk=jk,mc_position=skyerr,lt3=w[dm<60].sum(),lt5=w[dm<100].sum(),
                     lt7=w[dm<140].sum(),bright_k=w[kk<8].sum(),faint_k=w[kk>=25].sum()))
    return rows

def run(coloured,partial=False):
    a=alternatives()
    rows=[]
    old={**ts.fl.odds.reference(),**ts.models()}
    trial=pd.read_csv(fm.bk.D/'ensemble/scores.csv.gz')
    pipes=trial.pipeline.unique()
    if partial:pipes=[p for p in pipes if (D/f'grid_{p}.csv.gz').is_file()]
    for pipe in pipes:
        rows.extend(integrate(pipe,old['reference',pipe],a,coloured))
    z=pd.DataFrame(rows)
    table=[]
    for (pipe,scenario),u in z.groupby(['pipeline','scenario']):
        p=trial[(trial.pipeline==pipe)&(trial.metric.isin(['no_gaia_images','relaxed','al_gap','no_images']))&
           (trial.population.isin(['original','central','wide_bd','hybrid_max']))].copy()
        assert len(u)==3 and len(p)
        x=subtract({'total':u.ratio.sum()},u.old.sum(),p)
        p['field_model']=scenario
        for key,val in x.items():p[key]=val
        p['old_bg']=u.old.sum()*p.TP
        table.append(p)
    y=pd.concat(table,ignore_index=True)
    assert y.NFPP.eq(0).all()
    s=y.query("law=='a5' and metric=='no_gaia_images' and population=='original' and field_model=='main'")
    print((100*s.set_index('pipeline')[['old_bg','bg','FPP','adjusted']]).round(4).to_string())
    if not partial:
        prefix='two_band' if coloured else 'optical'
        for label,x in [('components',z),('results',y)]:
            file=D/f'{prefix}_{label}.csv.gz'
            if file.is_file():pd.testing.assert_frame_equal(x,pd.read_csv(file),rtol=2.e-7,atol=1.e-10,check_exact=False)
            else:x.to_csv(file,compression={'method':'gzip','mtime':1},index=False,float_format='%.13g')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run('--optical'not in sys.argv,'--partial'in sys.argv)
