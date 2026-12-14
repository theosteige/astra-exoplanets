"""Stress test for companions from 0.06 to 0.10 solar masses.

This script reports an extension of a TRICERATOPS analysis. Package
posterior probabilities and the integrated estimates are distinct. Use
one orbit and luminosity model for each simulated companion across the
photocenter, imaging and dilution. Apply the static spectral information
once. Retain the package weights for larger stars via the prior experiment.
"""
from pathlib import Path
from functools import lru_cache
import numpy as np,pandas as pd,sys,json,hashlib
from scipy.special import logsumexp
import epic211_integrated as old
from epic211_late_colors import MASS,BUCKET,LAWS
D=old.V/'ultracool'
@lru_cache(None)
def grids(law):
    with np.load(D/f'grid_{law}_16.npz')as f:
        assert len(set(f['seeds']))==12 and int(f['size'])==65536
        assert np.array_equal(f['mass'],MASS)and np.array_equal(f['radius'],BUCKET)
        assert f['clipped'].max()==0
        return {k:f[k]for k in f if '_'in k}
@lru_cache(None)
def rates(law):
    files=sorted(D.glob(f'orbit_{law}_14_*.csv'))
    if not files:raise FileNotFoundError(law)
    t=[pd.read_csv(p)for p in files]
    for a in t:
        assert a.n.sum()==16384
        np.testing.assert_allclose(a.lo,MASS[:-1],rtol=1.e-10)
        np.testing.assert_allclose(a.hi,MASS[1:],rtol=1.e-10)
    return t
@lru_cache(None)
def spectra(law,k):
    a=grids(law)[k]
    t=grids('target')[k]
    assert a.shape==(12,2,40,9) and t.shape==(12,2,1,9)
    u=logsumexp(t[:,0],axis=(1,2))
    den=logsumexp(u)-np.log(len(u))
    v=np.exp(a[:,0]-den)
    return v,np.exp(a[:,1]-2*den),np.exp(u-den)
def report(law,key,mode='strict'):
    w,w2,den=spectra(law,key)
    # Sum over each mass bin and radius group before averaging trials.
    a=np.stack([x[mode].to_numpy()for x in rates(law)])
    m=a.mean(axis=0)
    cap=w.mean(axis=0)*m[:,None]
    b=(m[:,None]*w).sum(axis=(1,2))
    sums=(w.mean(axis=0).sum(axis=1)@a.T)
    v=b.mean()
    np.testing.assert_allclose(cap.sum(),v,rtol=1.e-10)
    ess=b.sum()**2/np.sum(w2*m[None,:,None]**2)
    se=np.hypot(b.std(ddof=1),den.std(ddof=1)*v)/np.sqrt(len(b))
    res=dict(ultracool=v,low_ess=ess,phot_se=se,n_orbit=len(a)*16384,
             orbit_se=sums.std(ddof=1)/np.sqrt(len(a))if len(a)>1 else np.nan,
             below080=cap[MASS[1:]<=.08000001].sum(),large6=cap[:,BUCKET[:-1]>=6.].sum(),
             large8=cap[:,BUCKET[:-1]>=8.].sum())
    return res,cap
def settings(late):
    # Stay within the original labelling for the larger stellar population.
    # For the red-comparison allowance use the next higher available floor.
    label=dict(af45='strict',red='window12',allred='imaging12',full='window05',
               ground='window08',soft='every12',noK='strict',nosm='before',
               noouter='outside',noex='nothing',off='strict',age='strict',sqrt='strict')
    model=label.get(late,late)
    sed={'off':'off','sqrt':'sqrt'}.get(late,'conservative')
    return model,sed
def update(oldrow,add,scale=1.):
    # All odds are relative to the TP branch, which stays fixed. Remove
    # the old low-mass term, then add exactly one calibrated replacement.
    stp=oldrow['STP'];tp=oldrow['TP']
    np.testing.assert_allclose(stp/tp,oldrow['ratio']*oldrow['boost'],rtol=2.e-8)
    new=(oldrow['normal']+add*scale)*oldrow['boost']
    diff=tp*new-stp
    out={k:oldrow[k]/(1+diff) for k in old.SC if k!='STP'}
    out['STP']=tp*new/(1+diff)
    out['FPP']=(oldrow['FPP']+diff)/(1+diff)
    np.testing.assert_allclose(1.-sum(out[k] for k in old.GOOD),out['FPP'],atol=1.e-9)
    out['NFPP']=oldrow['NFPP']/(1+diff)
    return out
@lru_cache(None)
def reference():
    tab=pd.read_csv(old.W/'scenarios.csv')
    saved={k:dict(g)for k,g in tab.set_index(['test','pipeline']).iterrows()}
    return saved
def run(laws):
    ref=reference()
    pipes=[k[1]for k in ref if k[0]=='reference']
    info=[];bybin=[];revised=[]
    for law in laws:
        variants=rates(law)[0].columns[3:].tolist()
        for k in grids(law):
            for v in variants:
                if v.startswith('frac_'):continue
                z,c=report(law,k,v)
                info.append(dict(law=law,key=k,mode=v,**z))
                if v in ['strict','red','half','imaging05','off']and k.endswith('_base'):
                    for j,x in enumerate(c):
                        bybin.append(dict(law=law,key=k,mode=v,lo=MASS[j],hi=MASS[j+1],
                                 **{f'r{a:g}_{b:g}':y for a,b,y in zip(BUCKET,BUCKET[1:],x)}))
        for pipe in pipes:
            base=ref['reference',pipe]
            key=base['case']+'_'+base['shape']
            tests=[('reference','strict',1.),('reference','strict',2.),('reference','strict',.5)]
            for col in variants:
                if col.startswith('frac_') or col=='strict':continue
                model,sed=settings(col)
                prior='sed_'+sed if sed!='conservative'else 'orbit_'+model
                if prior=='orbit_strict':prior='reference'
                assert (prior,pipe)in ref,prior
                tests.append((prior,col,1.))
            for choice in ['no_eb_credit','triple_ceiling','no_twin_sed','bg2','noptp',
                          'boost','field_raw','field_restricted','field_miss25','field_low_pm','field_faint_i','mix']:
                tests.append((choice,'soft' if choice=='mix'else 'strict',1.))
            for prior,v,scale in tests:
                x=ref[prior,pipe]
                z,c=report(law,key,v)
                new=update(x,z['ultracool'],scale)
                revised.append(dict(law=law,pipeline=pipe,key=key,mode=v,prior=prior,scale=scale,
                    old_FPP=x['FPP'],normal=x['normal'],old_jk=x['jk_se'],**z,**new))
    q=pd.DataFrame(revised);mask=q['prior'].eq('reference')&q['mode'].eq('strict')&q.scale.eq(1.)
    assert mask.sum()==len(laws)*len(pipes)
    print((100*q[mask].pivot(index='law',columns='pipeline',values='FPP')).round(4).to_string())
    print((100*q[mask&q.pipeline.eq('primary')].set_index('law')[['normal','ultracool','large6','phot_se','orbit_se']]).round(4).to_string())
    label='' if len(laws)==len(LAWS) else 'partial_'
    for name,t in [('scenarios',q),('late_odds',pd.DataFrame(info)),('mass_radii',pd.DataFrame(bybin))]:
        t.to_csv(D/(label+name+'.csv.gz'),index=False,float_format='%.13g',compression={'method':'gzip','mtime':0})
if __name__=='__main__':run(sys.argv[1].split(',')if len(sys.argv)>1 else list(LAWS))
