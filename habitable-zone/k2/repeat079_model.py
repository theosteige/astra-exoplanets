"""Before-return likelihood. No observations or retrieval routines in this module."""
import sys
sys.path.insert(0,'design/interlock/imports')
import numpy as np
import pandas as pd
from pathlib import Path
from types import SimpleNamespace as NS
from scipy.special import log_ndtr,logsumexp
from functools import lru_cache
from deep_kernel import build
from anchored_model import trapezoid,projection
from search import phase,CAD,series
from repeat079_prior import R,PIVOT,EPOCH,PERIOD,MID,DUR,DEPTH,T
from interlock_status import OPT,MASK,BASE
from collections import defaultdict
from acquire import sha

GAP=.28
VETO=BASE|MASK|OPT|4194304
REPEAT=(51,52,53)
def align(e,t,f,q,b,tm,qm):
    """Keep only the two target flux reductions and the precision-matched mission flags."""
    assert np.isfinite(t).all() and np.all(np.diff(t)>.95*CAD)
    ts,ys=series(b)
    good=np.isfinite(tm);tm=tm[good];qm=qm[good].astype(int)
    assert np.all(np.diff(tm)>.95*CAD)
    def close(target,a):
        k=np.clip(np.searchsorted(a,target),1,len(a)-1)
        k-=abs(a[k-1]-target)<abs(a[k]-target)
        mask=abs(a[k]-target)<.00025
        assert len(np.unique(k[mask]))==mask.sum()
        return k,mask
    i,m=close(t,tm);j,n=close(t,ts)
    q=q.astype(int)
    keep=m&n&(((q|qm[i])&VETO)==0)&np.isfinite(f)&(f>0.)
    if keep.sum()<350:return None
    time=t[keep];h=f[keep]
    y=(h/np.median(h)-1.)*1.e6
    return NS(e=e,c=18,t=time,f=y,s=ys[j[keep]],n_fc=len(t),n_sff=len(ts),n_mission=len(tm),
        flag=q[keep]|qm[i[keep]],reset=.5*(time[1:]+time[:-1])[np.diff(time)>1.5*CAD])
def inject(a,exp):
    x=phase(a.t,exp.period,exp.epoch)
    if exp.kind=='impulse':h=(abs(x)<.5*CAD)*exp.duration*.865/CAD
    else:h=trapezoid(x,exp.duration)
    change=exp.sign*exp.depth*h
    return NS(**{**vars(a),'f':a.f-change,'s':a.s-.89*change})
def process(a):
    out={}
    for name in ('full','fc','ss'):
        s=build(a,mode=name)
        s.y=np.clip(s.y,-5.*s.sig,5.*s.sig)
        s.rho=max(0.,s.rho)
        out[name]=s
    return out
def filter_bank(s,tc,d,impulse=False):
    """Batched AR(1) WLS projection, exact relative sample times and two-sided coverage."""
    t=s.t
    start=np.searchsorted(t,tc-GAP,'right')
    stop=np.searchsorted(t,tc+GAP,'left')
    count=stop-start
    A=np.zeros(len(tc));B=A.copy();cover=A.copy();exposures=A.astype(int)
    for n in np.unique(count):
        if n<12:continue
        ids=np.flatnonzero(count==n)
        k=start[ids,None]+np.arange(n)[None,:]
        x=t[k]-tc[ids,None];duration=d[ids,None]
        loss=trapezoid(x,duration)
        area=loss.sum(axis=1)*CAD/(duration[:,0]*.865)
        cover[ids]=area;exposures[ids]=(loss>.025).sum(axis=1)
        flank=np.minimum((x<-.5*(duration+CAD)).sum(axis=1),(x>.5*(duration+CAD)).sum(axis=1))
        if impulse:loss=(abs(x)<.5*CAD)*.865*duration/CAD
        # Columns 0..2 span the independent baseline, 3 is the transit.
        u=x/.20
        mat=np.stack([np.ones_like(u),u,u*u,loss],axis=-1)
        ar=s.rho**(np.diff(x,axis=1)/CAD)
        inv=1./(1.-ar**2)
        z=np.empty_like(mat)
        z[:,0]=mat[:,0]
        z[:,1:]=(mat[:,1:]-ar[:,:,None]*mat[:,:-1])*inv[:,:,None]
        z[:,:-1]-=ar[:,:,None]*z[:,1:].copy()
        # z equals Q @ mat before subtraction of the conditional baseline.
        X=mat[:,:,:3]
        gram=X.transpose(0,2,1)@z
        coef=np.linalg.solve(gram[:,:,:3],gram[:,:,3:])
        w=(z[:,:,3]-(z[:,:,:3]@coef)[:,:,0])/s.sig**2
        good=flank>=3
        A[ids]=np.where(good,np.maximum(0.,np.sum(w*loss,axis=1)),0.)
        B[ids]=np.where(good,np.sum(w*(-s.y[k]),axis=1),0.)
    ok=(A>1.e-15)&(cover>=.63)&(exposures>=2)
    return NS(A=A,B=B,valid=ok,exposures=exposures,cover=cover)
def score(ab,sg):
    return sg*ab.B/np.sqrt(np.maximum(1.e-25,ab.A))
def total(ab,sg):
    b=ab.B.sum();a=ab.A.sum()
    return sg*b/np.sqrt(a)if a>1.e-15 else 0.
def fixed(streams,p,e,d):
    t=streams['full'].t
    nums=np.arange(np.ceil((t[0]-e)/p),np.floor((t[-1]-e)/p)+1)
    k=e+p*nums
    g={n:filter_bank(s,k,np.full_like(k,d))for n,s in streams.items()}
    x=g['full']
    for sg in [1,-1]:
        res={n:total(f,sg)for n,f in g.items()}
        z=score(x,sg)
        strong=sum(x.valid&(z>1.))
        ok=bool(x.valid.sum()>=3 and strong>=2 and res['full']>=4.5 and res['fc']>=3.5 and res['ss']>=2.)
        yield dict(sign=sg,n=len(k),n_valid=x.valid.sum(),n_strong=strong,**res,success=ok)
@lru_cache(maxsize=1)
def prediction():
    centers=pd.read_csv(R/'timing.csv.gz')
    posterior=pd.read_csv(R/'conditional.csv.gz')
    ix=np.searchsorted(centers['index'],posterior['index'])
    assert np.array_equal(centers['index'].values[ix],posterior['index'])
    assert np.isclose(posterior.weight.sum(),1.)and np.all(posterior.n>=3)
    assert abs(posterior.weight.values@posterior.period.values-PERIOD)<.01
    w=posterior.weight.to_numpy(copy=True);w/=w.sum()
    m=posterior.post_mean.to_numpy();s=posterior.post_sd.to_numpy();z=m/s
    logw=np.log(w)-.5*z*z-log_ndtr(z)
    return NS(p=centers.period.to_numpy(),e=centers.epoch.to_numpy(),d=centers.duration.to_numpy(),
        ix=ix,logw=logw,wt=np.bincount(ix,w,minlength=len(centers)),m=m,s=s,id=centers['index'].to_numpy())
def mat(t,indices,pred,impulse=False):
    m=len(pred.p)
    clock=pred.e+np.asarray(indices)[:,None]*pred.p
    x=filter_bank(t,clock.ravel(),np.tile(pred.d,len(indices)),impulse)
    return NS(**{k:u.reshape(len(indices),m)for k,u in vars(x).items()})
def integrate(g,sg,pred,subset=None,require=0):
    # Conditional positive normal depths, integrated analytically against
    # each C5 grid posterior. Average the prediction over every clock cell.
    if subset is None:subset=np.arange(g.A.shape[0])
    v=g.valid[subset].sum(axis=0)
    A=g.A[subset].sum(axis=0);B=g.B[subset].sum(axis=0)*sg
    m,s=pred.m,pred.s
    k=pred.ix
    post=1.+A[k]*s*s
    z=(m/s+B[k]*s)/np.sqrt(post)
    L=pred.logw+log_ndtr(z)+.5*(z*z-np.log(post))
    # Exposure-restricted predictive mass retains its prior penalty.
    if require:L=np.where(v[k]>=require,L,-np.inf)
    ln=logsumexp(L)
    idx=0
    if np.isfinite(ln):
        cell=np.bincount(k,np.exp(L-ln),minlength=len(A))
        idx=int(np.argmax(cell))
    return NS(index=idx,ln=ln,coverage=pred.wt@(v>=2),n=v,A=A,B=B)
def diagnostics(streams,pred,s,sg,idx):
    tc=pred.e[idx]+np.asarray(REPEAT)*pred.p[idx];d=np.repeat(pred.d[idx],3)
    check={n:filter_bank(a,tc,d)for n,a in streams.items()if n!='full'}
    info=s.A[:,idx];linear=s.B[:,idx]*sg
    z=linear/np.sqrt(np.maximum(info,1.e-25))
    above=s.valid[:,idx]
    n=above.sum();strong=(above&(z>1.50)).sum()
    center=linear.sum()/np.sqrt(max(info.sum(),1.e-25))
    shared=linear.sum()/info.sum() if info.sum()>1.e-15 else np.nan
    chi2=((z[above]-shared*np.sqrt(info[above]))**2).sum()
    res={n:total(f,sg)for n,f in check.items()}
    return dict(n=n,n_strong=strong,z=center,depth=shared,chi2=chi2,**res,
        **{f'z{k}':u for k,u in zip(REPEAT,z)},**{f'cover{k}':u for k,u in zip(REPEAT,s.cover[:,idx])})
def predict(streams,signs=(1,-1),aliases=False):
    pred=prediction()
    s=streams['full']
    g=mat(s,REPEAT,pred)
    comp=mat(s,REPEAT,pred,True)
    for sg in signs:
        # Only a single preregistered clock may qualify. Rival period
        # scores are stress tests, never rescue trials.
        fit=integrate(g,sg,pred,require=2)
        alt=integrate(comp,sg,pred)
        k=fit.index
        d=diagnostics(streams,pred,g,sg,k)
        ok=bool(fit.coverage>=.45 and fit.ln>=5. and fit.ln>alt.ln and d['n']>=2
            and d['n_strong']>=2 and d['z']>=4.60 and d['fc']>=3.50 and d['ss']>=2.00
            and d['chi2']<=9.21 and all(d['z'+str(j)]> -1.50 for j in REPEAT))
        result=dict(sign=sg,index=pred.id[k],p=pred.p[k],e=pred.e[k],d=pred.d[k],middle=pred.e[k]+PIVOT*pred.p[k],
               prediction=fit.ln,impulse=alt.ln,p_coverage=fit.coverage,qualify=ok,**d)
        if aliases:
            all_cycle=integrate(g,sg,pred)
            odds={'P':all_cycle.ln,'2P0':integrate(g,sg,pred,[1]).ln,'2P1':integrate(g,sg,pred,[0,2]).ln}
            for m in range(3):odds['3P'+str(m)]=integrate(g,sg,pred,[m]).ln
            for m in [2,3]:
                ii=np.arange(51*m,53*m+1)/float(m)
                other=mat(s,ii,pred)
                odds['div'+str(m)]=integrate(other,sg,pred).ln
            for key,value in odds.items():result['ln_'+key]=value
            result['min_delta']=odds['P']-max(v for k,v in odds.items()if k!='P')
        yield result
