"""Read-only K-band and native-band decomposition of the field terms.

Record two K-band hypotheses for each injected binary configuration. The
native formula follows TRICERATOPS 1.1.0 for the two emitters combined.
'Omit' ignores the second star's K light, maximizing the remaining area
under monotone completeness. The native likelihood and all 15 published
package scenario results are compared to the old run for each seed.
"""
from pathlib import Path
import sys, time, copy
from unittest.mock import patch
import numpy as np
import pandas as pd
import epic211_horne as h
import epic211_marginals as eng
from scipy.special import logsumexp

D=eng.OUT/'field_motion'
CASES='primary pdc sff flat mild noise empirical horne horne-125 horne-150 horne-flat horne-no0 horne-no01 horne-no38 horne-dr4 pos sap8'.split()
KEYS=['BTP','BEB','BEBx2P']
N=200000
def kcontrast(l,incl,binary):
    idx=l['idxs'][incl]
    delta=-l['delta_Kmags'][idx]
    if not binary:return delta,delta
    # Reproduce the *contrast*, not the likelihood, in the K band.
    def pair(filt):
        f=eng.ml.flux_relation
        s=f(np.array([l['M_s']]),filt)
        primary=f(l['masses_comp'][idx],filt)
        secondary=f(l['masses'][incl],filt)
        p=l['fluxratios_comp_K' if filt=='K' else 'fluxratios_comp'][idx]
        q=secondary/(secondary+s)*(p/(primary/(primary+s)))
        assert np.all((q<1)&(q>=0))
        return -2.5*np.log10(p/(1-p)+q/(1-q))
    np.testing.assert_allclose(pair('Vis'),-l['delta_mags_list'][0][incl],atol=1.e-10,rtol=0)
    both=pair('K')
    assert np.all(both<=delta+1.e-8)
    return both,delta

def run(case):
    assert __debug__ and case in CASES
    D.mkdir(exist_ok=True,parents=True)
    tag=f'{case}_{N}_2001'
    stem=eng.OUT/'field'/tag
    ref=pd.read_csv(stem.with_suffix('.csv')).set_index('seed')
    old=dict(np.load(stem.with_suffix('.npz')))
    source,opts=h.setup(case) if case.split('-')[0]in ('horne','sap8','pos')else eng.setup_variant(case)
    assert opts['filt']=='Vis' and not opts['parallel']and not opts['drop_scenario']
    original=eng.ml._log_mean_exp
    output=[];begin=time.monotonic()
    for row,seed in enumerate(np.arange(2001,2017)):
        assert seed==old['seed'][row]
        seen=set()
        def trace(logw,*,N_total):
            val=original(logw,N_total=N_total)
            f=sys._getframe(1)
            key=f.f_code.co_name[4:]
            if key not in KEYS:return val
            if key in seen:key+='x2P'
            assert key in KEYS and key not in seen
            seen.add(key)
            l=f.f_locals
            raw=l['lnL_twin' if key.endswith('x2P')else 'lnL']
            np.testing.assert_allclose(logw,raw+l['lnprior_companion'],rtol=0.,atol=0.)
            incl=np.isfinite(logw)
            dm=-l['delta_mags_list'][0][incl]
            assert np.all(dm>=0.)
            tix=np.minimum(239,(20.*dm).astype(int))
            score=raw[incl]+np.log(l['N_comp']/.1/3600.**2)-np.log(N_total)
            test=np.full(240,-np.inf)
            np.logaddexp.at(test,tix,score)
            np.testing.assert_allclose(test,old[key][row],atol=2.e-8,rtol=0.)
            both,omit=kcontrast(l,incl,key!='BTP')
            # K bins preserve the faint edge for the K-band sensitivity test.
            ib=np.floor(both*5).astype(int)
            io=np.floor(omit*5).astype(int)
            groups,idx=np.unique(np.column_stack((tix,ib,io)),axis=0,return_inverse=True)
            part=np.full(len(groups),-np.inf)
            np.logaddexp.at(part,np.ravel(idx),score)
            np.testing.assert_allclose(logsumexp(test),logsumexp(part),atol=2.e-8,rtol=0.)
            output.append(pd.DataFrame(dict(seed=seed,term=key,t=groups[:,0],k=groups[:,1],omit=groups[:,2],weight=part)))
            return val
        tar=copy.deepcopy(source)
        np.random.seed(seed)
        with patch.object(eng.ml,'_log_mean_exp',trace):tar.calc_probs(N=N,**opts)
        assert seen==set(KEYS)
        scores={x.scenario:v for x,v in zip(tar.probs.itertuples(index=False),tar.lnZ)}
        assert len(scores)==15
        for key,v in dict(scores,FPP=tar.FPP,NFPP=tar.NFPP).items():
            np.testing.assert_allclose(v,ref.loc[seed,key],atol=1.e-8,rtol=0.)
        print(case,seed,'verified',round(time.monotonic()-begin,1),flush=True)
    df=pd.concat(output,ignore_index=True)
    path=D/f'grid_{case}.csv.gz'
    if path.exists():
        pd.testing.assert_frame_equal(df,pd.read_csv(path),check_exact=False,rtol=1.e-11,atol=1.e-9)
    else:df.to_csv(path,index=False,compression={'method':'gzip','mtime':1},float_format='%.15g')
if __name__=='__main__':
    for case in (CASES if sys.argv[1:]==['all'] else sys.argv[1:]):run(case)
