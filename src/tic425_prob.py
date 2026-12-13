"""Monte Carlo scatter and location of the leading scenarios.
Report unmodified code values, and a clearly labelled counterfactual
dropping the resolved 62.6-arcsec neighbor. Keep every sensitivity case.
"""
import numpy as np,pandas as pd
from pathlib import Path
import re
HOME=Path('results/tic425561347')
TR=Path('results/bright/validation/425561347')
T=425561347;K=425561258
def report():
    entries=[];all=[]
    for f in sorted(TR.glob('425561347_*_*.csv')):
        if f.stem.endswith('_stars'):continue
        t,c,m,tag,star,scale,N,ns,seed=f.stem.split('_')
        p=pd.read_csv(f)
        cases=p.scenario.str.startswith('N')
        near=p.ID==K
        assert np.isclose(p.prob.sum(),1.) and np.isclose(p.prob[cases].sum(),p.NFPP.iloc[0],atol=3.e-13)
        FP=p.FPP.iloc[0];NFP=p.NFPP.iloc[0]
        KN=p.prob[near].sum()
        xx=(p.prob.where(cases&~near,0.)).sum()
        v=dict(curve=c,phot=tag,field=star,scale=float(scale),N=int(N),ns=int(ns))
        meta=dict(**v,seed=int(seed))
        z=dict(**meta,FPP=FP,NFPP=NFP,K=KN,resolvedFPP=(FP-KN)/(1-KN),resolvedNFPP=xx/(1-KN))
        for label in p.scenario.unique():
            z[label]=p.loc[p.scenario==label,'prob'].sum()
        entries.append(z)
        all.append(p.assign(**meta))
    d=pd.DataFrame(entries)
    d.to_csv(HOME/'validation_runs.csv',index=False,float_format='%.10g')
    q=pd.concat(all,ignore_index=True)
    q.to_csv(HOME/'validation_scenarios.csv',index=False,float_format='%.10g')
    stats=[];group=list(v)
    for ix,b in d.groupby(group):
        row=dict(zip(group,ix));row['runs']=len(b)
        for k in ['FPP','NFPP','K','resolvedFPP','resolvedNFPP']:
            s=b[k]
            for key,val in [('mean',s.mean()),('std',s.std()),('min',s.min()),('med',s.median()),('max',s.max())]:
                row[k+'_'+key]=val
        stats.append(row)
    a=pd.DataFrame(stats)
    a.to_csv(HOME/'validation_summary.csv',index=False,float_format='%.10g')
    print(a[['curve','phot','field','scale','N','runs','FPP_mean','FPP_max','NFPP_mean','NFPP_max','resolvedFPP_mean','resolvedNFPP_mean']].round(6).to_string(index=False),flush=True)
    main=q[(q['field']=='clean')&(q.phot=='main')&(q.scale==1)&(q.curve=='soar')&(q.N==1500000)]
    print(main.groupby(['ID','scenario']).prob.mean().nlargest(12).to_string(),flush=True)
if __name__=='__main__':report()
