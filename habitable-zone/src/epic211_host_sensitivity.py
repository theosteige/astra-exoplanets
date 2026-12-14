"""Conditional false-positive budgets for EPIC 211904757, separate from TRICERATOPS.

Never sum likelihoods from alternate reductions. Use a single target-planet
denominator per scenario. These sensitivity tests are not calibrated model
probabilities. They cannot turn a non-robust native result into validation.
"""
from pathlib import Path
import hashlib,sys,json,gzip
import numpy as np
import pandas as pd
import epic211_track_scores as ts
import epic211_integrated as native
from epic211_track import table
ROOT=Path(__file__).resolve().parents[1]
V=native.W.parent
ALT=V/'alternating'
FIELD=V/'field_motion'
W=V/'agegrid'
OUT=V/'joint_limits'
NODES=np.array([.5,1.,2.,3.,5.,8.,10.])
LAWS=['young','a1','a2','a3','a5','a8','a10']
BG=['BTP','BEB','BEBx2P']
RESID=['PEB','PEBx2P','SEB','SEBx2P','DEB','DEBx2P']
ALTER={'horne-dr4':'horne','empirical':'primary'}
def show(tag,df):
    table('../joint_limits/'+tag,df.reset_index(drop=True))
def check_age():
    p=ROOT/'age211'
    paths=json.loads((p/'provenance.json').read_bytes())['generated_outputs']
    for key in ['age_posteriors_fine.npz','age_likelihood_sensitivity_all.csv']:
        f=p/'results'/key
        assert hashlib.sha256(f.read_bytes()).hexdigest()==paths[str(f.relative_to(ROOT))]['sha256']
    r=pd.read_csv(p/'results/age_likelihood_sensitivity_all.csv').set_index('variant')
    a=np.load(p/'results/age_posteriors_fine.npz',allow_pickle=False)
    t=a['age_fine']
    assert np.all(np.diff(t)>0)
    hats=np.column_stack([np.interp(t,NODES,h)for h in np.eye(len(NODES))])
    np.testing.assert_allclose(hats.sum(axis=1),1)
    out=[]
    for k in ['E1','E2','E3']:
        (full,)=[s for s in a if s.startswith(k+'_')]
        raw=a[full]
        np.testing.assert_allclose(np.trapezoid(raw,t),1,rtol=1.e-7)
        for law in ['flat','log']:
            u=raw if law=='flat'else raw/t
            u=u/np.trapezoid(u,t)
            w=np.trapezoid(u[:,None]*hats,t,axis=0)
            ok=t<=2
            small=np.trapezoid(u[ok],t[ok])
            if law=='flat':np.testing.assert_allclose(small,r.loc[full,'P_le_2Gyr'],atol=.005)
            assert w.min()>=0 and np.isclose(w.sum(),1.)
            out.append(dict(age=k+'_'+law,source=full,age_prior=law,p_le2=small,
                p_lt05=np.trapezoid(u[t<=.5],t[t<=.5]),p_gt10=np.trapezoid(u[t>=10],t[t>=10]),**dict(zip(LAWS,w))))
    weights=pd.DataFrame(out)
    show('age_weights.csv',weights)
    return weights
def base_terms():
    ref=pd.read_csv(native.W/'scenarios.csv')
    x=pd.concat([ref[ref.test=='reference'],pd.DataFrame(list(ts.models().values()))],ignore_index=True)
    assert len(x)==x.pipeline.nunique()==17 and (x.boost==1).all() and x['NFPP'].max()==0
    x=x.sort_values('pipeline').set_index('pipeline')
    z=x[native.SC].div(x.TP,axis=0)
    assert set(native.SC)==set([*BG,*RESID,*native.GOOD,'EB','EBx2P','STP'])
    np.testing.assert_allclose(z.STP,x.normal+x.ultra,atol=2.e-12)
    np.testing.assert_allclose(1-z[native.GOOD].sum(axis=1)/z.sum(axis=1),x.FPP,atol=2.e-12)
    z['signal']=z[native.GOOD].sum(axis=1)
    z['other']=z[RESID].sum(axis=1)
    z['normal']=x.normal
    z['test_case']=[ALTER.get(key,key)for key in z.index]
    z['transfer']=z.index!=z.test_case
    z['previous_FPP']=x.FPP
    show('input_odds.csv',z.reset_index())
    return z
def by_case(z,x,label='ratio'):
    assert not x.case.duplicated().any()
    y=z.test_case.map(x.set_index('case')[label])
    assert np.isfinite(y).all()and (y>=0).all(),x.shape
    return y
def alternatives(z):
    f=pd.read_csv(FIELD/'two_band_components.csv.gz')
    ecc=pd.read_csv(ALT/'paired/orbital_ratios.csv.gz')
    tp=pd.read_csv(ALT/'photometric.csv')
    sec=pd.read_csv(ALT/'paired/secondary_ratios.csv.gz')
    core=pd.read_csv(ALT/'paired/monotonic/survival.csv.gz')
    f0=f[f.scenario=='main'].pivot(index='pipeline',columns='term',values='old')
    np.testing.assert_allclose(z[BG],f0.loc[z.index,BG],atol=2.e-12)
    plans=[]
    def add(key,model='cons_adv_dyn',terms='both',eclipse='raw',kind='surface',hours=.5,factor=.30,
            escape=.1,twice='timed_mid',field='main',ap='mission',n=2):
        sky=f[f.scenario==field].pivot(index='pipeline',columns='term',values='ratio').loc[z.index,BG]
        assert (sky>=0).all(axis=None)
        joint=ecc[(ecc.astrometry=='weak')&(ecc.model==model)&(ecc.terms==terms)]
        eb0=by_case(z,joint)
        eb2=by_case(z,tp[tp.model==twice])
        if eclipse!='none':
            a=sec if kind=='surface'else core
            sel=a[(a.rule==eclipse)&(a.min_campaigns==n)&(a.factor==factor)&(a.hours==hours)&(a.aperture==ap)&(a.spectra==model)&(a.terms==terms)]
            np.testing.assert_allclose(by_case(z,sel,'before'),eb0,atol=2.e-10)
            eb1=by_case(z,sel)*(1-escape)+eb0*escape
            assert (eb1<=eb0+1.e-11).all()
            if escape==.1:np.testing.assert_allclose(eb1,by_case(z,sel,'missed10'),atol=2.e-11)
        else:eb1=eb0
        rows=z[['signal','other','normal','test_case','transfer']].copy()
        rows['config']=key;rows['eb1_before']=eb0;rows['eb1']=eb1;rows['eb2']=eb2
        rows['field']=sky.sum(axis=1)
        rows['fixed_part']=rows.other+rows.normal+rows.eb1+rows.eb2+rows.field
        rows['max_cool_at_1pct']=rows.signal/99.-rows.fixed_part
        rows['without_cool']=rows.fixed_part/(rows.signal+rows.fixed_part)
        plans.append(rows.reset_index())
    add('paired')
    add('no_occultation',eclipse='none')
    add('alt_curve',ap='wide')
    add('large_slack',eclipse='double',hours=1.)
    add('low_contrast',factor=.12)
    add('core',kind='monotone',factor=.5)
    add('core_double',kind='monotone',factor=.5,hours=1.,eclipse='double')
    add('rv_only',terms='rv')
    add('af_only',terms='af')
    add('half_log',terms='half')
    add('phot_only',terms='phot')
    add('cooler',model='p3200_dyn_nom')
    add('timed_twin',twice='timedsmall_mid')
    add('circular_twin',twice='circular_mid')
    add('broad_sky',field='broad_position')
    add('miss10_sky',field='miss10')
    add('no_optical_sky',field='no_optical')
    add('more_sky',field='empirical_30')
    add('no_k2_sky',field='no_k2')
    add('cool_no_eclipse',model='p3200_dyn_nom',terms='half',eclipse='none',field='miss10')
    add('weaker',model='p3200_dyn_nom',terms='both',eclipse='double',kind='monotone',
        factor=.50,hours=1.,field='miss10')
    terms=pd.concat(plans,ignore_index=True)
    assert not terms.duplicated(['pipeline','config']).any()and np.isfinite(terms.fixed_part).all()
    show('binary_and_field.csv',terms)
    return terms
def coeval(x,p):
    by=['pipeline','metric','population']
    f=x[x.law.isin(LAWS)].copy()
    assert not f.duplicated([*by,'law']).any()
    frames=[]
    m=['odds','ge6','ge12','phot_mc','orbit_mc']
    # Shared seeds and target denominator across age nodes. Do not
    # attribute a sqrt(n) benefit to age averaging. Linear error sums
    # bound the SD if the marginal SD estimates are adequate.
    for row in p.itertuples():
        sub=f[by+m].copy()
        sub[m]=sub[m].mul(f.law.map(row._asdict()),axis=0)
        a=sub.groupby(by,as_index=False,sort=True)[m].sum()
        a['age']=row.age
        frames.append(a)
    allages=pd.concat([x[by+m+['law']].rename(columns={'law':'age'}),*frames],ignore_index=True)
    assert np.isfinite(allages[m]).all(axis=None)
    assert not allages.duplicated([*by,'age']).any()
    return allages
def combine(c,z):
    res=c.merge(z,on='pipeline',how='inner',validate='many_to_many')
    assert len(res)==len(c)*z.config.nunique()
    res['total_fp']=res.fixed_part+res.odds
    res['fraction']=res.total_fp/(res.signal+res.total_fp)
    res['margin']=res.max_cool_at_1pct-res.odds
    res['cool_err_sum']=res.phot_mc+res.orbit_mc
    np.testing.assert_array_equal(res.margin>0.,res.fraction<.01)
    assert (res.fraction>=res.without_cool).all()
    return res
def run(prelim=False):
    OUT.mkdir(exist_ok=True,parents=True)
    x=base_terms()
    z=alternatives(x)
    p=check_age()
    if prelim:return
    a=pd.read_csv(W/'scores.csv.gz')
    assert set(a.law)==set([*LAWS,'bright','faint','hot','cold'])
    assert set(x.index)==set(a.pipeline)
    c=coeval(a,p)
    # Full crossed matrix for the paired reference. Additional binary and
    # field assumptions varied around the same base and a weaker response.
    main=combine(c,z[z.config=='paired'])
    groups=['age','population','metric']
    assert (main.groupby(groups).size()==17).all()
    show('grid.csv.gz',main)
    keep=c[c.age.isin(['E1_flat','E2_flat','E2_log','a1','a5'])&c.metric.isin(['fixed','weak','relaxed','check'])&c.population.isin(['original','central','wide_bd','hybrid_max'])]
    stress=combine(keep,z)
    show('stress.csv.gz',stress)
    exact=main.loc[~main.transfer].copy()
    idx=exact.groupby(groups).fraction.idxmax()
    summary=exact.loc[idx].sort_values(groups)
    summary=summary.merge(exact.assign(n_above=exact.fraction>=.01).groupby(groups).n_above.sum().reset_index(),on=groups)
    show('worst.csv.gz',summary)
    for frame,name in [(main,'full'),(stress,'stress')]:
        print(name,len(frame),'nominal with units of percent')
        view=frame[(frame.config=='paired')&(frame.metric=='fixed')&(frame.population=='original')&frame.age.isin(['a5','a1','E1_flat','E2_flat','E2_log'])]
        if name=='full':
            print((view.pivot(index='pipeline',columns='age',values='fraction')*100).round(4).to_string())
    # Recover the unmodified incoming low-mass update as a partition check.
    q=a.join(x[['other',*BG,'normal','EB','EBx2P','signal']],on='pipeline')
    v=q.other+q[BG].sum(axis=1)+q.normal+q.EB+q.EBx2P+q.odds
    np.testing.assert_allclose(v/(v+q.signal),q.FPP,atol=2.e-10)
    print('incoming ratios and 1 percent inequalities verified',len(q))
if __name__=='__main__':
    assert __debug__
    run('prelim' in sys.argv)
