"""Reconcile native EB results and alternative eclipse and Gaia scenarios.

The compared models use the same temporal data, each under one reduction.
No threshold decisions, population odds or independent-detection claims here.
"""
from pathlib import Path
import numpy as np,pandas as pd
import json,hashlib,sys
from scipy.special import logsumexp
import epic211_sb_physics as post
D=post.D
W=post.W
def lmean(x):
    return logsumexp(x)-np.log(len(x))
def odds(x,y):
    # Pair randomized batches with the same scramble seed.
    assert len(x)==len(y) and len(x)>1
    x=np.array(x);y=np.array(y)
    lo=x.max();hi=y.max()
    a=np.exp(x-lo);b=np.exp(y-hi)
    v=np.exp(lo-hi)*(a.sum()-a)/(b.sum()-b)
    return np.exp(lo-hi)*a.sum()/b.sum(),(len(v)-1)**.5*v.std(),v.min(),v.max()
def summarize():
    z=pd.concat([pd.read_csv(p).assign(group=p.name.split('_')[0])for p in sorted(D.glob('*_16_5728.csv'))],ignore_index=True)
    assert (z.N==65536).all() and set(z.seed)==set(range(5728,5736))
    assert not z.duplicated(['case','seed','model']).any()
    rows=[];native=[];refs={}
    for case,t in z.groupby('case',sort=False):
        tp='tpflat' if 'flat'in case else 'tp'
        def values(m):return t[t.model==m].sort_values('seed').lnZ.to_numpy()
        y=values(tp)
        refs[case]=(y,values('singleall'))
        for label,p in t.groupby('model'):
            p=p.sort_values('seed')
            assert len(p)==len(y)==8
            x=p.lnZ.to_numpy()
            ratio,err,lo,hi=odds(x,y)
            s=logsumexp(x)
            rows.append(dict(case=case,model=label,group=p.group.iloc[0],reference=tp,
              nrep=len(p),N=p.N.sum(),lnZ=lmean(x),lnZ_tp=lmean(y),ratio=ratio,se=err,loo_min=lo,loo_max=hi,
              ess=np.exp(2*s-logsumexp(2*x-np.log(p.ess.to_numpy()))),largest=max(np.exp(x-s)*p.maximum),
              lnL_max=p.lnL.max(),invalid=p.invalid.sum()))
        # Show the original unaltered random Monte Carlo runs alongside.
        p=pd.read_csv(D.parent/'conditional'/f'{case}_200000_2001.csv')
        for m in ['TP','EB','EBx2P']:
            a=p[m].to_numpy();b=p.TP.to_numpy()
            r,se,lo,hi=odds(a,b)
            native.append(dict(case=case,model=m,nrep=len(a),N=p.N.sum(),lnZ=lmean(a),lnZ_tp=lmean(b),
                ratio=r,se=se,loo_min=lo,loo_max=hi))
    pd.DataFrame(rows).to_csv(D/'photometric.csv',index=False)
    pd.DataFrame(native).to_csv(D/'unaltered.csv',index=False)
    return refs
def joint(refs):
    z=post.posterior()
    for mode in ('al','base','blend','band'):
        table=pd.read_parquet(W/f'values_{mode}.parquet')
        z=z.merge(table,how='left',on=['group','seed','sample'],validate='one_to_one')
    z['mass'],z['split'],z['g'],z['gb']=post.photometry(z)
    assert not z.isna().any(axis=None)
    rows=[];cells=[];leaders=[]
    def parts(a):
        yield 'alone','none','none',np.zeros(len(a))
        for scenario,al,rv in [('base','base','base'),('blend','blend','blend'),('weak','weak','blend'),('band','band','band')]:
            astro=a['al_'+al].to_numpy()
            spec=a['spec_'+rv+'_nom'].to_numpy()
            yield scenario,'node','none',astro
            yield scenario,'none','profiled_depth',spec
            yield scenario,'node','profiled_depth',astro+spec
            yield scenario,'node','wide_rotation',astro+a['spec_'+rv+'_rot'].to_numpy()
            yield scenario,'node','profiled_grid',astro+a['specmax_'+rv+'_rot'].to_numpy()
            yield scenario,'node','half_log',astro+.5*spec
            yield scenario,'best_node','profiled_grid',a['almax_'+al].to_numpy()+a['specmax_'+rv+'_rot'].to_numpy()
    for case,(tp,phot) in refs.items():
        x=z['lw_'+case].to_numpy()
        good=np.isfinite(x)
        a=z[good];x=x[good]
        ids=a.seed.to_numpy()
        n=16*np.log(2)
        seeds=range(5728,5736)
        ix=[ids==s for s in seeds]
        den=logsumexp(phot+n)
        pre=np.array([logsumexp(x[i])-n for i in ix])
        assert np.max(abs(pre-phot))<1.0001e-5
        retained=np.exp(logsumexp(pre+n)-den)
        for scen,al,rv,add in parts(a):
            xx=x+add
            y=np.array([logsumexp(xx[i])-n for i in ix])
            ratio,err,lo,hi=odds(y,tp)
            r0,se0,_,_=odds(y,phot)
            w=np.exp(xx-logsumexp(xx))
            rows.append(dict(case=case,scenario=scen,astro=al,spectra=rv,
               retained=retained,lnZ=lmean(y),ratio=ratio,se=err,loo_min=lo,loo_max=hi,
               conditional_ratio=r0,conditional_se=se0,ess=1./np.sum(w*w),
               largest=w.max(),max_add=add.max(),q_mean=np.sum(w*a.q.to_numpy()),
               e_mean=np.sum(w*a.e.to_numpy()),secondary_geometric=np.sum(w*(a.b2<1+a.k).to_numpy())))
            if (al,rv)in [('node','profiled_depth'),('none','none')]:
                for j in np.argpartition(-w,10)[:10]:
                    b=a.iloc[j]
                    leaders.append(dict(case=case,scenario=scen,seed=b.seed,sample=b['sample'],weight=w[j],lnLR=add[j],
                       **{k:b[k]for k in ['q','k','e','w','b1','b2','ci','f','mass','split','g','gb']}))
                for loq,hiq in [(0,.40),(.4,.6),(.6,.8),(.8,.95),(.95,1.00001)]:
                    ind=(a.q>=loq)&(a.q<hiq)
                    cells.append(dict(case=case,scenario=scen,q_lo=loq,q_hi=min(1.,hiq),
                       fraction=w[ind].sum(),ratio=ratio*w[ind].sum(),n=ind.sum()))
        print(case,'captured',round(retained,8),flush=True)
    pd.DataFrame(rows).to_csv(D/'same_period.csv',index=False)
    pd.DataFrame(cells).to_csv(D/'same_period_mass.csv',index=False)
    pd.DataFrame(leaders).sort_values(['case','scenario','weight'],ascending=[True,True,False]).to_csv(D/'same_period_leaders.csv',index=False)
    def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    rec={p.name:sha(p)for p in sorted(W.iterdir()) if p.suffix in ('.gz','.parquet')}
    (D/'local_cache.json').write_text(json.dumps(dict(raw_cases=len(z),local_sha256=rec,edge_counts={
      s:int(z['edge_'+s].sum())for s in ['base','blend','band']}),sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    refs=summarize()
    if 'phot' not in sys.argv:joint(refs)

