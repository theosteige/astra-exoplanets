"""Raw local likelihood challenge on the censored K2SFF only."""
import numpy as np
from joint import win,shape,CAD,mad


def preliminary(v):
    return (v['arms'] and .29<=v['ratio']<=1.42 and .35<=v['radius']<=3.05
            and v['strong']>=2 and v['drop']>=3. and v['chi']<=2.65
            and (not np.isfinite(v['odd']) or abs(v['odd'])<=3.4)
            and v['rating']>=4.35 and v['z']>=(5.15 if v['mode']=='pair' else 5.65))


def local(v,blocks,degree,bound,key):
    D,p,e,sg=v['duration'],v['period'],v['epoch'],v['sign']
    detail=[]
    for arm,(t,y)in zip(('L','R'),blocks,strict=True):
        sigma=max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])*2**-.5)
        for cy in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
            mid=e+p*cy
            a=dict(**key,degree=degree,arm=arm,cycle=cy,center=mid,used=False)
            detail.append(a)
            m=win(t,y,sigma,mid,D,degree,bound)
            if m is None:continue
            h=shape(m.x,D)
            core=h>.08
            area=h.sum()*CAD/(.87*D)
            a.update(inside=core.sum(),area=area,white=m.sig,red=m.red,rejected=m.reject)
            if core.sum()<2 or area<.5:continue
            k=m.K@h;diag=np.diag(m.K)
            w=h@k;u=-sg*h@m.ky
            # Analytic removal, including reprojecting the polynomial. The
            # covariance, clipping set and hyperparameters are kept fixed.
            valid=core&(diag>1.e-20)
            ix=np.flatnonzero(valid)
            wd=w-k[valid]**2/diag[valid];ud=u+sg*k[valid]*m.ky[valid]/diag[valid]
            good=wd>1.e-15
            if w<=1.e-15 or not good.any():continue
            j=np.flatnonzero(good)[np.argmin(ud[good]/np.sqrt(wd[good]))]
            a.update(used=True,w=w,u=u,depth=u/w,se=w**-.5,z=u/np.sqrt(w),
                     omit=mid+m.x[ix[j]],wd=wd[j],ud=ud[j],core_z=ud[j]/np.sqrt(wd[j]))
    obs=[a for a in detail if a['used']]
    n=len(obs);out=dict(**key,degree=degree,n=n,z=np.nan,drop=np.nan,core=np.nan,left=np.nan,
                       right=np.nan,chi=np.nan,odd=np.nan,depth=np.nan,se=np.nan,dominance=np.nan)
    if n<2:return out,detail
    u,w,ud,wd=([a[k] for a in obs] for k in ('u','w','ud','wd'))
    u,w,ud,wd=map(np.asarray,(u,w,ud,wd))
    total=u.sum();info=w.sum();depth=total/info
    z=lambda mask:u[mask].sum()/w[mask].sum()**.5 if mask.any() else np.nan
    left=np.array([a['arm']=='L' for a in obs])
    even=np.array([a['cycle']%2==0 for a in obs])
    odd=np.nan
    if even.any() and (~even).any():
        m=w[even].sum();b=w[~even].sum()
        odd=(u[even].sum()/m-u[~even].sum()/b)/np.sqrt(1./m+1./b)
    out.update(z=total/info**.5,drop=min((total-u)/(info-w)**.5),core=ud.sum()/wd.sum()**.5,
               left=z(left),right=z(~left),chi=np.linalg.norm((u/w-depth)*np.sqrt(w))/np.sqrt(n-1),
               odd=odd,depth=depth,se=info**-.5,dominance=u.max()/total if total>0 else np.nan)
    return out,detail


def stable(v):
    return (v['n']>=2 and v['z']>=5.1 and v['drop']>=2.75 and v['core']>=2.8
            and v['left']>=2.25 and v['right']>=2.25 and v['chi']<=2.2
            and (not np.isfinite(v['odd']) or abs(v['odd'])<=3.1) and v['dominance']<=.76)


def screen(r,v,blocks):
    key=dict(epic=r.epic,mode=v['mode'],sign=v['sign'],rank=v['rank'])
    flag=preliminary(v)
    v.update(preliminary=flag,raw_z=np.nan,raw_drop=np.nan,raw_core=np.nan,raw_radius=np.nan,
             stable=False,shortlist=False)
    details=[];summary=[]
    if not flag:return summary,details
    for degree,width in ((1,3.4),(2,3.85)):
        rec,rows=local(v,blocks,degree,width,key)
        details.extend(rows);summary.append(rec)
    v['raw_z'],v['raw_drop'],v['raw_core']=[min(q[k]for q in summary)for k in ('z','drop','core')]
    if all(q['n']>=2 and q['depth']>0 for q in summary):
        v['raw_radius']=109.076*r.r*np.sqrt(1.e-6*np.mean([q['depth']for q in summary]))
    v['stable']=all(stable(q)for q in summary)
    v['shortlist']=(v['stable'] and v['rating']>=4.9 and .45<=v['raw_radius']<=2.8 and
                    (v['n_forecast']>=1 or v['raw_z']>=7.3))
    return summary,details
