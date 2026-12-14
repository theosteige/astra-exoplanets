"""Discovery-only aliases conditional on the EPIC 211407372 dip. No C18 coverage data."""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from fill_ensemble import HERE,TARGET,emit,read
from fill_access import authorize,roster
from fill_phot import observations,groups,clean,profile,STEP
from relay_power import interval

T0=2365.2214
DUR=.093637685562064
AMP=2200.
N=32768*10
REPS=511


def witness(s,p,t,d):
    _,q=profile(s,d)
    mid=.5*(s.t[0]+s.t[-1])
    k=np.rint((mid-t)/p)
    x=(t+k*p-s.t[0])/STEP
    idx=np.rint(x).astype(int)
    ok=(idx>=0)&(idx<len(q))
    j=idx.clip(0,len(q)-1)
    ok&=q[j,1]>0.
    a=np.flatnonzero(ok)
    valid=q[:,1]>0.
    order=np.cumsum(valid)-1
    return a,order[idx[a]],q[valid,0],q[idx[a],1]


def weighted(gather,Np,random=None):
    L=np.zeros(Np)
    for a,j,z,w in gather:
        off=0 if random is None else int(random.integers(len(z)))
        u=np.roll(z,off)
        L[a]+=u[j]*w
    return L


def stats(z,w,sumll,sg,allp=True):
    score=np.divide(sg*z,w,out=np.zeros(len(z)),where=w>0.)
    f=sg*AMP*z-.5*(AMP*w)**2
    return dict(peak_z=score.max(),peak_ll=f.max(),lnmean=logsumexp(f)-np.log(len(f)),
                K2_conditioned=logsumexp(f+sumll)-logsumexp(sumll))


def paths(z,w,missing,cad,p,t,d,amplitude,source,sg):
    score=np.divide(sg*z,w,out=np.zeros(len(z)),where=w>0.)
    f=sg*amplitude*z-.5*(amplitude*w)**2
    ll=missing+f
    post=np.exp(ll-logsumexp(ll))
    (a,b),=interval(18)
    k=np.rint((.5*(a+b)-t)/p)
    pred=t+k*p
    visible=(pred>a+d/2)&(pred<b-d/2)
    r=dict(source=source,epoch=t,duration=d,amp=amplitude,sign=sg,peak=score.max(),p_peak=p[np.argmax(score)],
        peak_ll=f.max(),p_ll=p[np.argmax(f)],lnmean=logsumexp(f)-np.log(len(p)),
        K2_conditioned=logsumexp(ll)-logsumexp(missing),N=len(p),C18_window=sum(post[visible]),
        C18_window_geometric=visible.mean(),Nlike2=np.sum(cad>=2))
    peak=[]
    keep=ll.copy()
    for order in range(1,26):
        j=np.argmax(keep)
        if not np.isfinite(keep[j]):break
        index=abs(p/p[j]-1.)<2.*d/(4746.-t)
        keep[index]=-np.inf
        peak.append(dict(**r,order=order,period=p[j],prob=post[index].sum(),K2_weight=missing[j],tess_ll=f[j],
                  combined_ll=ll[j],tess_z=score[j],effective_n=cad[j],inside=visible[j],forecast=pred[j]))
    return r,peak


def run(digest):
    authorize(digest)
    r,=[r for r in roster()[0].itertuples()if r.epic==TARGET]
    assert r.train==5 and r.test==18
    old,resets,products=observations(r)
    k2=clean(old['fc'])
    assert set(g['sector']for g in products)=={7,34,45,46}
    p=np.geomspace(r.prv,r.pem,N)
    rng=np.random.default_rng(211407372)
    ranked=[];logs=[];diagnostics=[];tests=[]
    for model,t,d,amplitude in [('main',T0,DUR,AMP),('alternate',T0,DUR,AMP),('main',T0,.115,1950.),
             ('main',T0-.007,DUR,AMP),('main',T0+.007,DUR,AMP),('main',T0,DUR,1700.)]:
        parts=groups(products,model)
        assert len(parts)==4 and all(s.t[-1]-s.t[0]<p[0]for s in parts)
        witness_list=[witness(s,p,t,d) for s in parts]
        # K2 C5 allows at most one earlier and no later event in this period domain.
        assert t-2*p.min()<k2.t[0] and t+p.min()>k2.t[-1]
        _,q=profile(k2,d)
        j=np.rint((t-p-k2.t[0])/STEP).astype(int)
        ok=(j>=0)&(j<len(q))
        dep=np.zeros(N)
        v,w=q[j[ok]].T
        dep[ok]=np.minimum(amplitude*v*w-.5*(amplitude*w)**2,0.)
        count=np.zeros(N,dtype=int)
        wsum=np.zeros(N)
        for a,_,_,w in witness_list:
            wsum[a]+=w*w;count[a]+=1
        sigma=np.sqrt(wsum)
        z=weighted(witness_list,N)
        for sign in (1,-1):
            info,modes=paths(z,sigma,dep,count,p,t,d,amplitude,model,sign)
            logs.append(info)
            ranked.extend(modes)
        if model=='main'and t==T0 and d==DUR and amplitude==AMP:
            for i in range(REPS+1):
                value=z if i==0 else weighted(witness_list,N,rng)
                for sign in (1,-1):
                    s=stats(value,sigma,dep,sign)
                    diagnostics.append(dict(trial=i,sign=sign,**s))
                if i in (0,100,300,REPS):print('Shift',i,diagnostics[-2],flush=True)
            reg=read('findings/fill/diagnostics.csv')
            for row in reg[(reg.epic==TARGET)&reg.stress_pass].itertuples():
                if row.sign!=1:continue
                idx=np.argmin(abs(p-row.period))
                tests.append(dict(index=row.index,period=row.period,epoch=row.epoch,
                    nearest_period=p[idx],K2_weight=dep[idx],tess_ll=AMP*z[idx]-.5*(AMP*sigma[idx])**2,
                    tess_z=z[idx]/sigma[idx]if sigma[idx] else 0.,n=count[idx]))
    f=pd.DataFrame(diagnostics);perf=[]
    for sign,h in f.groupby('sign'):
        main=h[h.trial.eq(0)].iloc[0]
        b=h[h.trial.gt(0)]
        for kw in ('peak_z','peak_ll','lnmean','K2_conditioned'):
            perf.append(dict(sign=sign,key=kw,actual=main[kw],p_count=(1+sum(b[kw]>=main[kw]))/(len(b)+1),
                med=b[kw].median(),q95=b[kw].quantile(.95),q99=b[kw].quantile(.99)))
    for name,g in [('phase_null',f),('phase_stats',pd.DataFrame(perf)),('phase_models',pd.DataFrame(logs)),
                   ('phase_modes',pd.DataFrame(ranked)),('phase_registered',pd.DataFrame(tests))]:
        emit(HERE/(name+'.csv'),g)
    print(pd.DataFrame(perf).round(4).to_string(index=False))
    print(pd.DataFrame(ranked).head(10)[['period','prob','K2_weight','tess_z','tess_ll','effective_n','inside']].round(5).to_string(index=False))


if __name__=='__main__':run(sys.argv[1])
