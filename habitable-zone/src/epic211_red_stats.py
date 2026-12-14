"""Residual tails and joint recovery. The sampling unit is one star."""
from pathlib import Path
import json, os, hashlib, sys
import numpy as np
import pandas as pd
from scipy.stats import beta
TOP=Path(__file__).resolve().parents[1]
HERE=TOP/'reports/epic211904757/gaia_images/red'
EXTERNAL=HERE.parent/'external/real_controls.csv'
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def seal():
    names='red_af red_fetch red_paths red_stats red_plan motion cool sky sky_psf sky_detect windows recovery binary calibration lsf'.split()
    paths=[TOP/'src'/('epic211_'+v+'.py')for v in names]
    paths+=[EXTERNAL,TOP/'astrom211/run_exclusion.py',HERE.parent/'detector.sha256',
            HERE.parent/'sky_mapper/frozen.sha256']
    paths+=[HERE/v for v in ['analysis.md','plan.sha256','roles.csv','EpochImage_inputs.json',
                                'af_learn_full.csv','sm_peaks_learn.csv','af_paths_learn.csv.gz',
                                'calibration_learn.json','by_star_learn.csv']]
    buf=''.join(f'{h(p)}  {os.path.relpath(p,HERE)}\n' for p in paths)
    with (HERE/'analysis.sha256').open('x') as f:f.write(buf)
    print(h(HERE/'analysis.sha256'),len(paths))
def verification():
    for line in (HERE/'analysis.sha256').read_text().splitlines():
        digest,name=line.split(maxsplit=1)
        assert h(HERE/name)==digest,name
def quantiles(d):
    return dict(zip('minimum q01 q05 q16 median q84 q95 q99 maximum'.split(),np.quantile(d,[0,.01,.05,.16,.5,.84,.95,.99,1])))
def upper(k,n):
    return float(beta.ppf(.95,k+1,n-k))if k<n else 1.
def study(group):
    assert group in ('learn','audit')
    if group=='audit':verification()
    roster=pd.read_csv(HERE/'roles.csv')
    af=pd.read_csv(HERE/f'af_{group}_full.csv').set_index('sid')
    d=pd.read_csv(HERE/f'af_paths_{group}.csv.gz')
    sm=pd.read_csv(HERE/f'sm_peaks_{group}.csv')
    pc=pd.read_csv(EXTERNAL)
    assert len(af)==(156 if group=='learn' else 87)
    assert set(d.sid)==set(af.index[af.ny>=25]) and set(sm.sid)==set(af.index)
    assert set(roster[roster.case==group].source_id)==set(af.index)
    ok=af[af.ny>=25]
    info=dict(group=group,n_stars=len(af),eligible=len(ok),n_tracks=len(d))
    info['residual']={k:quantiles(ok[k].to_numpy(float)) for k in ['minz','maxz','zmed','chi','bp_rp','ny']}
    info['static_positive_counts']={str(v):int((ok.maxz>=v).sum())for v in [12,24,30,45]}
    info['static_negative_counts']={str(v):int((ok.minz<=-v).sum())for v in [12,24,30,45]}
    info['mapper']={}
    for (mode,sign),a in sm[sm.sign!=0].groupby(['mode','sign']):
        info['mapper'][f'{mode}_{sign}']=dict(n=len(a),z=quantiles(a.z),
            passed=int(a.passed.sum()),passed15=int(a.passed15.sum()))
    info['external']={}
    for (mode,sign),a in pc.groupby(['kind','sign']):
        b=a[a.color.between(1.98,3.3)]
        info['external'][f'{mode}_{sign}']={str(v):dict(n=len(a),red=len(b),n_all=int((a.score>=v).sum()),
            aligned=int((a.aligned>=v).sum()),red_aligned=int((b.aligned>=v).sum()),
            missed=list(a.id[a.aligned<v]))for v in [24,30,45]}
    keys=['base','faint']
    info['directional']={}
    for m in keys:
        for s in 'zel':
            c=d[f'{m}_clean_{s}']
            d[f'{m}_response_{s}']=np.minimum(d[f'{m}_pos_{s}']-c,c-d[f'{m}_neg_{s}'])
            info['directional'][m+'_'+s]=dict(residual=quantiles(c),minimum_response=quantiles(d[f'{m}_response_{s}']))
        info['directional'][m+'_track_medians']=quantiles(d.groupby('sid')[m+'_clean_z'].median())
    z,e,l=[d[[m+'_response_'+s for m in keys]].min(axis=1)for s in 'zel']
    records=[]
    info['tests']={}
    for threshold in [24,30,45]:
        eligible=(z>=threshold)&(e>=5.)&(l>=5.)
        for sign,sg in [('pos',1.),('neg',-1.)]:
            missed=[]
            for m in keys:
                x,y,w=[d[m+'_'+sign+'_'+s]*sg for s in 'zel']
                missed.append((x<12)|(y<2.)|(w<2.))
            flags=(missed[0]|missed[1])&eligible
            t=pd.DataFrame(dict(sid=d.sid,eligible=eligible,missed=flags,
                    missed_base=eligible&missed[0],missed_faint=eligible&missed[1])).groupby('sid').sum()
            t=t[t.eligible>0].copy()
            t['fraction']=t.missed/t.eligible
            records.append(t.reset_index().assign(threshold=threshold,sign=sign))
            num=int((t.missed>0).sum())
            assert len(t)>0
            info['tests'][f'{threshold}_{sign}']=dict(stars=len(t),n_eligible=int(t.eligible.sum()),n_missed=int(t.missed.sum()),
                any_miss=num,mean_star_miss=float(t.fraction.mean()),upper_any=upper(num,len(t)),
                p95_fraction=float(np.quantile(t.fraction,.95)),max_fraction=float(t.fraction.max()))
    pd.concat(records,ignore_index=True).to_csv(HERE/f'by_star_{group}.csv',index=False,float_format='%.9g')
    info['criteria']=dict(coverage=len(ok)>=.90*len(af),negative_extremes=int((ok.minz<=-24).sum())<=.05*len(ok),
          positive_miss=info['tests']['30_pos']['mean_star_miss']<=.02,
          negative_miss=info['tests']['30_neg']['mean_star_miss']<=.02,
          yield_min=min(info['tests']['30_'+s]['stars']for s in ['pos','neg'])>=.8*len(af),
          mapper=min(v['n'] for v in info['mapper'].values())>=.80*len(af)and max(v['passed15']/v['n']for v in info['mapper'].values())<=.05)
    info['calibration_ok']=bool(all(info['criteria'].values()))
    (HERE/f'calibration_{group}.json').write_text(json.dumps(info,allow_nan=False,indent=2)+'\n')
    print(info['criteria'])
    print(info['tests']['30_pos'],info['tests']['30_neg'])
if __name__=='__main__':
    if sys.argv[1]=='seal':seal()
    elif sys.argv[1]=='verify':verification()
    else:study(sys.argv[1])

