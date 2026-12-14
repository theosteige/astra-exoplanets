"""Collect both contrast and mass conditional evidences in one native run.

All 15 native scenarios are evaluated. A trace leaves each returned
log evidence unchanged. The legacy static curve provides only a numerical
cross-check against earlier seeded native experiments. The environmental
priors for scientific analysis are integrated from the saved likelihoods.
"""
import json, sys, time, copy
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy.special import logsumexp
import epic211_horne as h
import epic211_marginals as engine
from epic211_field_evidence import KEYS
from epic211_odds import SC, BOUND

BASE=h.OUT.parent
CACHE=engine.Path('external_pixels/211904757/pixelterms')
BINS=240
def observe():
    original=engine.ml._log_mean_exp
    ll={}; rec={}; raw={}
    def trace(logw,*,N_total):
        val=original(logw,N_total=N_total)
        frame=sys._getframe(1)
        func=frame.f_code.co_name
        assert func.startswith('lnZ_')
        key={'TTP':'TP','TEB':'EB'}.get(func[4:],func[4:])
        if key in raw:key+='x2P'
        assert key in SC and key not in raw
        raw[key]=float(val)
        if key not in KEYS and key not in BOUND:return val
        l=frame.f_locals
        likelihood=l['lnL_twin' if key.endswith('x2P') else 'lnL']
        np.testing.assert_allclose(logw,likelihood+l['lnprior_companion'],atol=0.,rtol=0.)
        if key in KEYS:
            incl=np.isfinite(logw)
            dm=-l['delta_mags_list'][0][incl]
            assert (dm>=0.).all()
            ix=np.minimum((dm*20.).astype(int),BINS-1)
            score=likelihood[incl]+np.log(l['N_comp']/.1/3600.**2)
            r,u=np.loadtxt(engine.OUTC/'primary.csv',delimiter=',',unpack=True)
            np.testing.assert_allclose(score+2*np.log(np.interp(dm,u,r)),logw[incl],atol=1.e-6,rtol=1.e-10)
            rec['none_'+key]=logsumexp(score)-np.log(N_total)+2*np.log(2.2)
            tab=np.full(BINS,-np.inf)
        else:
            incl=np.isfinite(likelihood)
            q=l['qs_comp'][incl]
            assert np.all((q>0)&(q<=1.000001))
            ix=np.minimum((q*engine.NGRID).astype(int),engine.NGRID-1)
            tab=np.full(engine.NGRID,-np.inf)
            score=likelihood[incl]
            dm=-l['delta_mags_list'][0][incl]
            rule=engine.ml.lnprior_bound_TP if key.endswith('TP') else engine.ml.lnprior_bound_EB
            def assess(radius):
                pr=rule(float(l['M_s']),l['plx'],radius)
                return logsumexp(score+np.where(dm<0.,-np.inf,np.minimum(0.,pr)))-np.log(N_total)
            rec['none_'+key]=assess(np.full(len(dm),2.2))
            r,u=np.loadtxt(engine.OUTC/'primary.csv',delimiter=',',unpack=True)
            np.testing.assert_allclose(assess(np.interp(dm,u,r)),val,atol=1.e-8,rtol=0.)
        np.logaddexp.at(tab,ix,score)
        np.testing.assert_allclose(logsumexp(tab),logsumexp(score),atol=1.e-8,rtol=0.)
        ll[key]=tab-np.log(N_total)
        return val
    return trace,raw,ll,rec
def run(case,n=16,N=200000,start=2001):
    source,args=h.setup(case) if case.split('-')[0]in ('horne','sap8','pos')else engine.setup_variant(case)
    assert args['filt']=='Vis'and not args['parallel']and not args['drop_scenario']
    CACHE.mkdir(exist_ok=True,parents=True)
    t=time.monotonic()
    out=[];allgrids={}
    for seed in range(start,start+n):
        tmp=CACHE/f'{case}_{N}_{seed}.npz'
        if not tmp.exists():
            a=copy.deepcopy(source)
            fn,raw,g,terms=observe()
            np.random.seed(seed)
            with patch.object(engine.ml,'_log_mean_exp',fn):
                a.calc_probs(N=N,**args)
            assert len(raw)==15 and len(g)==12 and not getattr(a,'FPP_degenerate',False)
            assert a.NFPP==0.
            for key,z in zip(a.probs.scenario,a.lnZ):
                np.testing.assert_allclose(raw[key],z,atol=1.e-9,rtol=0.)
            item=dict(case=case,N=N,seed=seed,M_s=float(a.stars.iloc[0].mass),
                FPP=float(a.FPP),NFPP=float(a.NFPP),**raw,**terms)
            np.savez_compressed(tmp,record=json.dumps(item),**g)
        with np.load(tmp)as f:
            item=json.loads(f['record'].item())
            assert item['case']==case and item['seed']==seed and item['N']==N
            out.append(item)
            for k in [*KEYS,*BOUND]:allgrids.setdefault(k,[]).append(f[k])
        print(case,seed,round(time.monotonic()-t,2),flush=True)
    for folder,columns in [('field',KEYS),('conditional',BOUND)]:
        stem=BASE/folder/f'{case}_{N}_{start}'
        path=stem.with_suffix('.npz')
        csv=stem.with_suffix('.csv')
        if path.exists():
            ref=pd.read_csv(csv)
            with np.load(path)as f:
                for k in columns:
                    np.testing.assert_allclose(np.array(allgrids[k]),f[k][:n],atol=1.e-8,rtol=0.)
            cols=['FPP','NFPP',*SC,*['none_'+i for i in columns]]
            np.testing.assert_allclose(pd.DataFrame(out)[cols].values,ref[cols].values[:n],atol=1.e-8,rtol=1.e-13)
            print('Verified against earlier independent run',folder,case,n,flush=True)
            continue
        if case=='primary':raise ValueError('Expected archived reference')
        np.savez_compressed(path,N=N,seed=np.arange(start,start+n),**{k:np.stack(allgrids[k])for k in columns})
        pd.DataFrame(out).to_csv(csv,index=False)
if __name__=='__main__':
    for case in sys.argv[1].split(','):run(case,*map(int,sys.argv[2:]))

