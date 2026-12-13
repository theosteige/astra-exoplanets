"""Timing sensitivity of the *known planets only* to gravity from the 40.75 d orbit.
Weights are model-conditional. Each draw uses an identical initial template for b
and c and the orbits are re-shot to keep the nominal linear ephemerides.
The eight-block scatter is a numerical sensitivity diagnostic for this single
scrambled Sobol net, not a posterior uncertainty.
"""
from hip_ttv_score import *
from scipy.special import softmax
def logratio(a,b,w=0):
    return logsumexp(a+w)-logsumexp(b+w)
def stats(x,lp):
    q=np.argsort(x)
    w=softmax(lp)
    v=x[q]
    cum=np.cumsum(w[q])-.5*w[q]
    lo,med,hi,p95=np.interp([.16,.5,.84,.95],cum,v)
    return dict(mlo=lo,mmid=med,mhi=hi,p95=p95,p_under4=w[x<4.].sum(),p_over10=w[x>10.].sum(),
                ESS=1/(w@w),maxw=w.max())
def weights(m):
    return dict(uniform=np.zeros_like(m),rv=-.5*((m-7.68)/2.)**2,approx=-.5*((m-8.)/2.)**2,
                broad=-.5*((m-10.)/5.)**2)
def results(label,test='ref',require=True):
    src=TRIAL/label
    meta=json.loads((src/'meta.json').read_text())
    files=sorted((J/label).glob(test+'_*.parquet'))
    if not files:return
    complete=len(files)*128==meta['proposed']
    if require and not complete:return
    parts=[]
    for idx,f in enumerate(files):
        a=pd.read_parquet(f)
        assert int(f.stem.split('_')[-1])==128*idx
        parts.append(a)
    d=pd.concat(parts,ignore_index=True)
    assert d.trial.is_unique and d.trial.is_monotonic_increasing
    return d,meta,complete
def summary(label,tests,partial=False):
    rows=[];profile=[];logs=[]
    for test in tests:
        x=results(label,test,require=not partial)
        if x is None:continue
        d,meta,complete=x
        m=d.long_M.to_numpy()
        n=len(m)
        for use in ['bc','b','c']:
            alt=sum([d[k+'_massive'].to_numpy() for k in use])
            null=sum([d[k+'_massless'].to_numpy() for k in use])
            assert np.isfinite(alt).any() and np.isfinite(null).any()
            for model,lp in weights(m).items():
                r=logratio(alt,null,lp)
                splits=np.array_split(np.arange(n),8)
                br=[logratio(alt[i],null[i],lp[i]) for i in splits]
                r0=stats(m,null+lp)
                rows.append(dict(label=label,test=test,complete=complete,mass_prior=model,use=use,
                        proposed=meta['proposed'],kept=meta['kept'],scored=n,n_alt=np.isfinite(alt).sum(),n_null=np.isfinite(null).sum(),
                        ln_ratio=r,ln_first_half=logratio(alt[:n//2],null[:n//2],lp[:n//2]),
                        ln_second_half=logratio(alt[n//2:],null[n//2:],lp[n//2:]),
                        block_min=np.min(br),block_max=np.max(br),block_sem=np.std(br,ddof=1)/np.sqrt(len(br)),
                        null_ESS=r0['ESS'],null_med=r0['mmid'],**stats(m,alt+lp)))
            if use=='bc':
                w=softmax(alt)
                for j in range(15):
                    sel=(m>=j*2)&(m<(j+1)*2)
                    profile.append(dict(label=label,test=test,complete=complete,j=j,center=2*j+1,n=sel.sum(),
                                paired_logratio=logratio(alt[sel],null[sel]),
                                logratio=logsumexp(alt[sel])-np.log(sel.sum())-logsumexp(null)+np.log(n),
                                fraction=w[sel].sum(),ess=1./(softmax(alt[sel])**2).sum()))
                logs.append(dict(label=label,test=test,complete=complete,n=n,minm=m.min(),maxm=m.max(),
                                 ref_max=alt.max(),null_max=null.max(),finite=np.isfinite(alt).sum()))
    return rows,profile,logs
def run(labels,partial=False):
    lists=[summary(label,list(CASES),partial) for label in labels]
    for j,t in enumerate(['timing_masses','timing_profile','timing_grid']):
        v=pd.DataFrame([r for result in lists for r in result[j]])
        if len(v):
            v.to_csv(J/(('check_' if partial else '')+t+'.csv'),index=False)
        if j==0 and len(v):
            sel=(v.use=='bc')&(v.mass_prior.isin(['uniform','rv']))&((v.test=='ref')|(v.mass_prior=='uniform'))
            print(v[sel][['label','test','complete','mass_prior','scored','ln_ratio','block_sem','mmid','p95','ESS']].round(3).to_string(index=False))
if __name__=='__main__':
    args=sys.argv[1:]
    run([x for x in args if x!='partial'] or ['modest','circle','high','inner'],partial='partial' in args)
