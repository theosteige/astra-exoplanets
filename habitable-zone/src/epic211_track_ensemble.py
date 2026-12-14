"""Paired sensitivity to orbital assumptions at much higher sample density.

The Gaia shape detector is deliberately omitted. Sky positions and WFCAM
use the same model as the 20-bank audit, without needing pixel refits for
each new trajectory. Only the low-mass secondary-host odds are replaced.
"""
from functools import lru_cache
from unittest.mock import patch
import argparse
import numpy as np
import pandas as pd
import epic211_track as t
import epic211_track_scores as ts

af=t.AF
fl=t.fl
D=t.D/'ensemble'
LAWS=['a5','a1','a8','hot','cold']
SEEDS=[947165+1009*i for i in range(12)]
NEXP=17
def measures(pop):
    x,y=af.mo.xy(pop,np.array([2007.857773,2016.059])-2017.5)
    rc,rk=np.hypot(x,y).T
    k,c=limits()
    cf=(af.joint.limit(rc,c)-pop.di.to_numpy()>=.35)
    old=(af.joint.limit(rk,k)-pop.dk.to_numpy()>=.15)
    far=rc>15000.
    off=np.zeros(len(pop),dtype=bool)
    raw,meta=t.joint(pop,(off,off,cf,old,far,None))
    assert np.array_equal(raw['per_epoch'],raw['no_gaia_images'])
    lr=weak_spec()
    spec=np.where(pop.q<=.23,1.,np.interp(pop.q,lr.q,lr.lr_weakest_supportable))
    prior=af.joint.prior(pop)
    ref=prior*spec
    weak=raw['relaxed']
    # In the .60-.75 arcsec transition, the AL photocentre transfer is
    # uncertain. Omit the AL constraint wherever the projected angular
    # displacement in the WFCAM image is 40 mas to one arcsecond.
    tests={k:raw[k]*ref for k in ['no_gaia_images','no_images','no_al','no_ir','no_k2',
        'relaxed','relaxed_no_images','max_response','al_gap','al_gap_loose',
        'completeness','ir_floor','cubic','phot_center','primary_center']}
    faint=raw['no_gaia_images']
    tests.update(
        halflog_sed=prior*np.sqrt(spec)*faint,
        no_sed=prior*faint,
        soft_cfht=ref*(.9*faint+.1*raw['no_images']),
        relaxed_soft_cfht=ref*(.9*weak+.1*raw['relaxed_no_images']),
        no_sed_relaxed=prior*weak)
    for close,ecc,label in [('suppressed','beta','beta'),('suppressed','thermal','thermal'),
        ('suppressed','low','low_e'),('smooth','uniform','smooth'),
        ('stable','uniform','stable'),('pericenter','uniform','pericenter'),
        ('stable','beta','stable_beta'),('stable','thermal','stable_thermal')]:
        w=af.joint.prior(pop,close=close,ecc=ecc)*spec
        tests[label]=w*faint
        tests[label+'_relaxed']=w*weak
    for z in tests.values():
        assert np.isfinite(z).all() and (z>=0.).all()
    return tests,meta
@lru_cache(None)
def limits():
    return pd.read_csv(af.K,comment='#',header=None).set_index(0)[1].sort_index(),af.joint.bound_cfht()[0]
@lru_cache(None)
def weak_spec():
    return pd.read_csv(af.colors.LR)

def runset(law,seed,nexp):
    pop=af.newpop(nexp,seed,law)
    gid=np.searchsorted(fl.M,pop.m2.to_numpy(),side='right')-1
    assert (gid>=0).all() and (gid<40).all()
    counts=np.bincount(gid,minlength=40)
    assert counts.min()>=2**nexp//40-2
    bets={}
    ess={}
    feature={}
    forms=['primary_radius_base','primary_flat_base']
    shape=np.array([fl.odds.spectra(law,p)[0].sum(axis=-1).mean(axis=0) for p in forms])
    assert shape.shape==(2,40)
    for i in range(0,len(pop),8192):
        block=pop.iloc[i:i+8192]
        b,met=measures(block)
        idx=gid[i:i+8192]
        for model,y in b.items():
            if model not in bets:
                bets[model]=np.zeros(40)
                ess[model]=np.zeros((2,2))
                feature[model]=np.zeros((2,8))
            bets[model]+=np.bincount(idx,weights=y,minlength=40)
            tr=y[None,:]*shape[:,idx]/counts[idx]
            ess[model][:,0]+=tr.sum(axis=1)
            ess[model][:,1]+=np.sum(tr*tr,axis=1)
            feature[model]+=tr@np.array([block.m2<.08,met['uk_use'],met['k2_mean_mas']<40.,
                 met['k2_mean_mas']>600.,met['k2_travel']>15.,met['al_power']<9.,
                 block.a<5.,block.a>50.]).T
    rows=[]
    diag=[]
    for model,y in bets.items():
        rates=y/counts
        np.testing.assert_allclose(shape@rates,ess[model][:,0],rtol=1e-11,atol=1e-16)
        rows.append(dict(model=model,**{f'm{i:02d}':v for i,v in enumerate(rates)}))
        for i,form in enumerate(forms):
            z,v=ess[model][i]
            diag.append(dict(model=model,shape=form,odds=z,ess=z*z/v if v else 0.,
                 **dict(zip(['sub_080','ir_centroid','under_40mas','over_600mas','move_15','al_below9','a_lt5','a_gt50'],
                          feature[model][i]/z if z else np.full(8,np.nan)))))
    return pd.DataFrame(rows).assign(law=law,seed=seed,nexp=nexp),pd.DataFrame(diag).assign(law=law,seed=seed,nexp=nexp)
def check():
    assert fl.sha(t.D/'track_weights.csv.gz')=='6a7fb400c344baa4bbbcd179215ee17847a0b1755c5da1f998103f0540f5186d'
    tab=pd.read_csv(t.D/'track_weights.csv.gz')
    a,_=runset('a5',723817,14)
    b=tab.query("seed==723817 and law=='a5'")
    for m in ['no_gaia_images','no_images','relaxed_no_images']:
        v=a[a.model==m].filter(regex='^m[0-9]+$').to_numpy()[0]
        np.testing.assert_allclose(v,b[b['mode']==m].sort_values('index').rate,rtol=1e-9,atol=1e-15)
    print('Matched previous banks for three omissions, 120 cell comparisons.',flush=True)
def simulate(laws):
    D.mkdir(parents=True,exist_ok=True)
    for law in laws:
        w=[];d=[]
        for s in SEEDS:
            a,b=runset(law,s,NEXP)
            print(law,s,b.iloc[:1][['ess','odds']].values.tolist(),flush=True)
            w.append(a);d.append(b)
        t.table('ensemble/'+law+'_weight.csv.gz',pd.concat(w,ignore_index=True))
        t.table('ensemble/'+law+'_info.csv.gz',pd.concat(d,ignore_index=True))
def analyze(laws):
    rows=[]
    p=ts.models()
    for law in laws:
        a=pd.read_csv(D/(law+'_weight.csv.gz'))
        assert set(a.seed)==set(SEEDS) and set(a.nexp)=={NEXP}
        dist=[]
        for _,h in a.groupby('seed'):
            assert h.model.is_unique
            dist.append({m:r.filter(regex='^m[0-9]+$').to_numpy(dtype=float) for m,r in h.set_index('model').iterrows()})
        fl.odds.spectra.cache_clear()
        rows.extend(fl.summarize(law,dist))
        with patch.object(fl.odds,'grids',ts.pix.pixel_grids),patch.object(fl.odds,'reference',lambda:p):
            fl.odds.spectra.cache_clear()
            rows.extend(fl.summarize(law,dist))
        fl.odds.spectra.cache_clear()
    out=pd.DataFrame(rows)
    assert not out.duplicated(['law','metric','population','pipeline']).any()
    assert np.isfinite(out[['FPP','NFPP','phot_mc','orbit_mc','odds']]).all().all()
    assert ((out.NFPP<=out.FPP)&(out.FPP>=out.STP)).all()
    if laws==LAWS:
        t.table('ensemble/scores.csv.gz',out)
    f=out.query("pipeline in ['primary','pdc','horne','flat','horne-flat'] and population=='original' and law=='a5'")
    print((f.pivot(index='metric',columns='pipeline',values='FPP')*100).round(4))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Checks required')
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=['verify','simulate','analyze','all'],default='all')
    parser.add_argument('--laws',nargs='+',choices=LAWS,default=LAWS)
    args=parser.parse_args()
    check()
    if args.mode in ['simulate','all']:simulate(args.laws)
    if args.mode in ['analyze','all']:analyze(args.laws)
