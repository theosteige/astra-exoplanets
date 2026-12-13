"""Illustrative future centers from joint timing likelihood and mass priors.
Condition on P40 being real. Not an evidence calculation or the primary schedule.
Integrate over shared discrete shapes and free timing endpoints in the four windows.
Variations in transit duration, nodes and observer systematics are omitted.
"""
from hip_ttv_summary import *
def quant(v,w,q):
    ix=np.argsort(v)
    cw=w[ix].cumsum()
    return np.interp(q,(cw-.5*w[ix])/cw[-1],v[ix])
def clocks(d,s,reps,seed,src):
    out=J/src
    out.mkdir(exist_ok=True)
    rng=np.random.default_rng(seed)
    pre=s.values(d,'massive')
    assert np.all(s.cyc==[-53,-8,0,1]),s.cyc
    left=[];right=[];lw=[];edge=[]
    n=len(d)
    t=time.monotonic()
    border=(abs(s.left)==s.grid[-1])|(abs(s.right)==s.grid[-1])
    for j in range(0,n,128):
        xx=d.iloc[j:j+128]
        save=out/f'clock_{s.ng}_{j:06d}_{seed}_{reps}.npz'
        u=(rng.uniform(size=(len(xx),1))+np.arange(reps)[None,:])/reps
        if not save.is_file():
            ln=s.calc(pre[j:j+128],True)
            I=logsumexp(ln,axis=1)
            m=np.isfinite(I)
            prob=np.zeros_like(ln)
            prob[m]=np.exp(ln[m]-I[m,None])
            C=prob.cumsum(axis=1)
            ix=np.vstack([np.minimum(np.searchsorted(c1,u1),s.ng-1) for c1,u1 in zip(C,u)])
            outdata=dict(l=s.left[ix],r=s.right[ix],w=I-s.base,e=prob[:,border].sum(1),trial=np.array(xx.trial))
            np.savez_compressed(save,**outdata)
            if j%2048==0:print(src,'clock grid',s.ng,j,n,round(time.monotonic()-t,2),flush=True)
        with np.load(save) as a:
            assert np.all(a['trial']==xx.trial.to_numpy())
            left.append(a['l']);right.append(a['r']);lw.append(a['w']);edge.append(a['e'])
    return np.vstack(left),np.vstack(right),np.concatenate(lw),np.concatenate(edge)
def forecast(label,src='wide',reps=24,seed=77421,span=60.,step=2.):
    vals=results(label,src)
    if vals is None:raise ValueError(f'{src} scores for {label} incomplete')
    b,meta,complete=vals
    d=load(label)
    assert np.all(d.trial.to_numpy()==b.trial.to_numpy()) and np.allclose(d.long_M,b.long_M)
    s=Score('long',wide=True,span=span,step=step)
    left,right,lp,edge=clocks(d,s,reps,seed,label)
    masses=d.long_M.to_numpy()
    W=weights(masses)
    bc=(b.b_massive+b.c_massive).to_numpy()
    vals=[];outputs=[];mix={}
    for kind,prior in [('flat',W['uniform']+bc),('rv',W['rv']+bc),('rv_only',W['rv'])]:
        w=softmax(prior+lp)
        mix[kind]=np.repeat(w/reps,reps)
        row=dict(label=label,test=src,case=kind,span=span,step=step,reps=reps,seed=seed,n=len(b),
               edge_prob=w@edge,finite=np.isfinite(lp).sum(),**stats(masses,prior+lp))
        vals.append(row)
        print(label,kind,'mass',round(row['mmid'],2),'ess',round(row['ESS'],2),'edge',round(row['edge_prob'],5))
    nominal=pd.read_csv(OUT/'followup'/'windows_hybrid_gp_high.csv').set_index('n')
    ref=BASE['long']
    for cycle in [-71,-53,-8,0,1]+list(range(2,31)):
        col=('pred_'+str(cycle) if (cycle==-71 or cycle>=2) else 'massive_long_'+str(cycle))
        if col not in d or d[col].isna().any():continue
        pos=(cycle-s.cyc.min())/s.day
        dt=d[col].to_numpy()[:,None]+(1.-pos)*left+pos*right
        center=2457000.+ref[0]+ref[1]*cycle
        rel=0.
        if cycle in nominal.index:rel=(nominal.loc[cycle].mid_bjd-center)*1440.
        dt=dt.ravel()-rel
        xx=dt.argsort()
        for kind,w in mix.items():
            xxw=w[xx];sw=xxw.cumsum()-.5*xxw
            lo,l,med,r,hi=np.interp([.025,.16,.5,.84,.975],sw,dt[xx])
            row=dict(label=label,test=src,case=kind,n=cycle,span=span,step=step,reps=reps,seed=seed,
                     reference_bjd=center+rel/1440.,linear=cycle in nominal.index,
                     p025_min=lo,p16_min=l,p50_min=med,p84_min=r,p975_min=hi,
                     pred_bjd=center+(rel+med)/1440.,prob_over30=w[abs(dt)>30].sum(),
                     prob_over60=w[abs(dt)>60].sum())
            outputs.append(row)
    suff='' if (span==60. and step==2.) else ('_'+str(span)+'_'+str(step))
    pd.DataFrame(vals).to_csv(J/f'forecast_fit_{label}{suff}.csv',index=False)
    y=pd.DataFrame(outputs)
    y.to_csv(J/f'forecast_{label}{suff}.csv',index=False)
    print(y.loc[y.n.isin([3,10,20])&(y.case=='rv'),['n','reference_bjd','p025_min','p50_min','p975_min','prob_over30']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        k,*p=arg.split(':')
        if k=='demo':forecast(k,src='ref',**({'span':float(p[0]),'step':float(p[1])} if p else {}))
        else:forecast(k,**({'span':float(p[0]),'step':float(p[1])} if p else {}))
