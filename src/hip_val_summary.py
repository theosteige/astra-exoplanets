"""Pool equal-size Monte Carlo estimates on the likelihood (not the log) scale."""
import numpy as np,pandas as pd
from scipy.special import logsumexp,softmax
from pathlib import Path
from collections import defaultdict
V=Path('results/hip8152/validation')
def update():
    sets=defaultdict(list)
    for path in sorted(V.glob('*_[0-9]*.csv')):
        k,num=path.stem.rsplit('_',1)
        if not num.isnumeric():continue
        sets[k].append(pd.read_csv(path))
    rows=[];sv=[]
    for k,vs in sets.items():
        v=vs[0];N=int(v.N.iloc[0])
        names=list(v.scenario);pids=v.ID.to_list()
        pos=np.array([0,3,9]);nf=np.arange(15,len(names))
        assert names[:4]==['TP','EB','EBx2P','PTP'] and names[9]=='DTP'
        assert all(list(u.scenario)==names and list(u.ID)==pids and u.N.iloc[0]==N for u in vs)
        z=np.stack([u.lnZ.values for u in vs])
        fpp=np.array([u.FPP[0] for u in vs])
        total=softmax(logsumexp(z,axis=0))
        calc=1.-softmax(z,axis=1)[:,pos].sum(1)
        assert np.max(abs(calc-fpp))<1.e-7
        rng=np.random.default_rng(640)
        count=rng.multinomial(len(z),np.ones(len(z))/len(z),size=4000)
        w=count@np.exp(z-np.max(z))
        fp=1.-np.sum(w[:,pos],axis=1)/w.sum(1)
        pooled=1.-total[pos].sum()
        pv=total.copy();pv[pos]=0
        j=pv.argmax()
        rows.append(dict(test=k,reps=len(vs),N=N,med=np.median(fpp),mean=np.mean(fpp),std=np.std(fpp),low=fpp.min(),high=fpp.max(),pooled=pooled,MClo=np.quantile(fp,.025),MChi=np.quantile(fp,.975),NFPP=total[nf].sum(),leading=names[j],leadFPP=total[j],ms=vs[0].M_s[0],rs=vs[0].R_s[0]))
        for h,n in enumerate(names):sv.append(dict(test=k,star=pids[h],scenario=n,prob=total[h],avg_prob=np.mean(softmax(z,axis=1)[:,h]),N=N,runs=len(z)))
    w=pd.DataFrame(rows)
    w.to_csv(V.parent/'validation_runs.csv',index=False)
    pd.DataFrame(sv).to_csv(V.parent/'validation_scenarios.csv',index=False)
    print(w[['test','reps','med','mean','high','pooled','MClo','MChi','NFPP','leading']].to_string(index=False))
if __name__=='__main__':update()
