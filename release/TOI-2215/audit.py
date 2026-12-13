"""Rebuild each TRICERATOPS probability vector from recorded log evidences.

No astronomy code or network needed. For a fresh integration see rerun_tr.py.
Run groups never pool observations or multiply their probabilities.
"""
from pathlib import Path
import math
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
HOST="425561347"
WIDE="425561258"
PLANET={"TP","PTP","DTP"}
def require(ok,why):
    if not ok: raise ValueError(why)

def vector(table):
    # Stable normalization in linear probability, preserving -inf exclusions.
    require(len(table)>=15 and (table.ID.astype(str).iloc[:15]==HOST).all(),"bad target rows")
    s=table.scenario
    require(set(s.iloc[[0,3,9]])==PLANET and s.iloc[:15].nunique()==15,"unexpected branch definitions")
    require(s.str.startswith("N").sum()==len(s)-15,"nearby branch count")
    ll=table.lnZ.to_numpy(float)
    require(np.isfinite(ll.max()) and not np.isnan(ll).any(),"invalid branch evidence")
    p=np.exp(ll-ll.max())
    p/=p.sum()
    require(np.allclose(p,table.prob,rtol=2e-9,atol=2e-14),"probability mismatch")
    near=s.str.startswith("N").to_numpy()
    fp=p[~s.isin(PLANET)].sum()
    nf=p[near].sum()
    for col,expected in [('FPP',fp),('NFPP',nf)]:
        require(np.allclose(table[col],expected,rtol=2e-8,atol=5e-14),col+" mismatch")
    wide=p[table.ID.astype(str)==WIDE].sum()
    row=dict(FPP=fp,NFPP=nf,wide=wide)
    # Scenario reweighting experiments, not fresh astronomical estimates.
    for i in [0,10,25,50]:
        dl=wide*(1.-i/100.)
        row['fp'+str(i)]=(fp-dl)/(1.-dl)
        row['nf'+str(i)]=(nf-dl)/(1.-dl)
    row['STP']=p[s=='STP'].sum()
    return row

def rebuild(data,validation):
    runs=[]
    for (config,seed),a in data.groupby(['config','trial'],sort=False):
        runs.append(dict(config=config,seed=seed,**vector(a)))
    r=pd.DataFrame(runs)
    rows=[]
    for config,b in r.groupby('config',sort=False):
        meta=validation[validation.config==config].iloc[0].to_dict()
        x=dict(**meta,runs=len(b))
        for col in ['FPP','NFPP','wide','fp0','nf0','fp10','nf10','fp25','nf25','fp50','nf50','STP']:
            values=b[col].to_numpy()
            x[col]=np.mean(values)
            if col in ['FPP','NFPP','nf25']:
                x[col+'_std']=np.std(values,ddof=1) if len(values)>1 else np.nan
                x[col+'_max']=values.max()
                x[col+'_min']=values.min()
        x['pass_mean']=x['FPP']<.01 and x['NFPP']<.001
        x['pass_each']=x['FPP_max']<.01 and x['NFPP_max']<.001
        rows.append(x)
    return r, pd.DataFrame(rows)

def verify(where=HERE/'validation',verbose=True):
    d=pd.read_csv(where/'branches.csv.gz',dtype={'ID':str},float_precision='round_trip')
    cfg=pd.read_csv(where/'cases.csv')
    saved=pd.read_csv(where/'summary.csv')
    # A missing group, a substituted seed or a changed replicate can leave
    # a plausible mean. Check the integration table and every summary field.
    actual=pd.read_csv(where/'integrations.csv',float_precision='round_trip')
    require(cfg.config.is_unique and set(d.config)==set(cfg.config),'missing/extra configuration')
    require((d.N==d.config.map(cfg.set_index('config').N)).all(),'wrong sample count')
    require(not d.duplicated(['config','trial','ID','scenario']).any(),'duplicate scenario')
    r,s=rebuild(d,cfg)
    require(not actual.duplicated(['config','seed']).any(),'duplicate run')
    pd.testing.assert_frame_equal(r,actual,check_dtype=False,check_exact=False,
                                  rtol=1.e-8,atol=4.e-14,check_like=True)
    require(len(cfg)==len(saved)==len(s) and s.config.is_unique,"inconsistent configuration counts")
    require((s.runs==s.planned).all(),"incomplete run")
    require((s.config==saved.config).all(),"configuration mismatch")
    pd.testing.assert_frame_equal(s,saved,check_dtype=False,check_exact=False,
                                  rtol=1.e-8,atol=4.e-14,check_like=True)
    if verbose:
        print(f"Recomputed {len(d):,} branch probabilities, {len(r)} integrations in {len(s)} configurations")
        print("Rows that miss a cutoff on the run mean, including withheld imaging tests")
        print(s[~s.pass_mean][['config','FPP','NFPP','wide']].to_string(index=False))
    return s

if __name__=='__main__': verify()
