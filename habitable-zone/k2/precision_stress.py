"""Descriptive stress tests of fixed K2 candidates on the discovery data alone."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.timeseries import LombScargle
from joint import CAD, shape
from search import mad, phase
import precision_fetch as src
from precision_search import DEST, save


def sources(e):
    r=src.roster()[e]
    assert not r.control
    p,m=src.source(e,r.train[0])
    with np.load(p,allow_pickle=False) as q:
        t=q['t']; flags=q['q']; f=q['f']
    good=(flags&(1130799|2048))==0
    mask=(flags&1572864)!=0
    gaps=np.r_[t[mask],.5*(t[:-1]+t[1:])[np.diff(t)>1.55*CAD]]
    def distance(x):
        return cKDTree(gaps[:,None]).query(x[:,None])[0] if len(gaps) else np.full(len(x),np.inf)
    y=(f/np.median(f[good])-1.)*1.e6
    c,u,s,meta=next(src.sff(e))
    for label,times,vals in [('FCOR',t[good],y[good]),('SFF',u,s)]:
        z=distance(times)
        scale=max(8.,mad(np.diff(vals)[np.diff(times)<1.5*CAD])/np.sqrt(2.))
        yield label,times,vals,scale,z


def fit(t,y,sig,tc,d,sg,degree,radius):
    k=abs(t-tc)<max(.24,radius*d)
    x=t[k]-tc
    f=y[k]
    h=shape(x,d,.13)
    u=(abs(x)>.63*d+.5*CAD)
    if (h>.2).sum()<2:
        return None
    if h.sum()*CAD/d<.34:
        return None
    X=np.vander(x/max(.24,radius*d),degree+1,increasing=True)
    keep=u.copy()
    for _ in range(4):
        if min(sum(keep&(x>0)),sum(keep&(x<0)))<4:
            return None
        normal=np.linalg.inv(X[keep].T@X[keep])
        resid=f-X@(normal@(X[keep].T@f[keep]))
        sc=max(sig,mad(resid[keep]))
        nxt=u&(abs(resid)<4.5*sc)
        if np.array_equal(nxt,keep):
            break
        keep=nxt
    core=~u
    V=sc**2*(np.eye(sum(core))+X[core]@normal@X[core].T)
    A=np.linalg.solve(V,h[core])
    info=h[core]@A
    err=info**-.5
    dep=-sg*resid[core]@A/info
    residual=resid[core]+sg*h[core]*dep
    return dict(tc=tc,n=int(sum(core)),depth=dep,error=err,z=dep/err,sigma=sc,
                max_contribution=float(np.max(-sg*resid[core]*A)/(max(abs(dep),err)*info)),
                chi=float(residual@np.linalg.solve(V,residual))/(len(residual)-1),
                support=h.sum()*CAD/d,near_flare=max(sg*resid[u]/sc,default=0.))


def epochs(t,zero,period):
    return range(int(np.ceil((t[0]-zero)/period)),int(np.floor((t[-1]-zero)/period))+1)


def aggregate(rows):
    if not rows:
        return dict(n=0)
    z=pd.DataFrame(rows)
    def average(g):
        if not len(g):
            return np.nan,np.nan
        w=g.error.to_numpy()**-2
        return np.average(g.depth,weights=w),w.sum()**-.5
    d,e=average(z)
    dd,de=average(z[z.index!=z.z.idxmax()])
    od,oe=average(z[z.cycle%2==1])
    ed,ee=average(z[z.cycle%2==0])
    return dict(n=len(z),depth=d,err=e,z=d/e,drop=dd/de,
                odd_even=(ed-od)/np.hypot(ee,oe),weakest=z.z.min(),
                clipped=sum(z.near_flare>4.5),worst=float(z.chi.max()),
                rms=float(np.sqrt(np.mean(((z.depth-d)/z.error)**2))),
                extreme=float(z.max_contribution.max()))


def evaluate(e,v):
    results=[]
    windows=[]
    rot=[]
    for label,t,y,sig,dist in sources(e):
        flat=np.clip(y,-5*mad(y),5*mad(y))
        omega=np.geomspace(1./min(40.,np.ptp(t)/2.),1/.13,14000)
        power=LombScargle(t,flat).power(omega,method='cython')
        j=np.argmax(power)
        rot.append(dict(epic=e,sign=v['sign'],p=v['p'],source=label,rotation=1./omega[j],power=power[j],
                        multiple=v['p']*omega[j],cycles_apart=abs(v['p']*omega[j]-round(v['p']*omega[j]))))
        for mode,degree,radius,exclude in [('ordinary',1,3.,0.),('quadratic',2,4.,0.),
                                           ('narrow',1,2.,0.),('reset_guard',1,3.,1.08),
                                           ('secondary',1,3.,0.),('half',1,3.,0.),('third',1,3.,0.)]:
            keep=dist>exclude*CAD
            p=v['p'] / (2 if mode=='half' else 3 if mode=='third' else 1)
            tc=v['first']+(.5*p if mode=='secondary' else 0.)
            rows=[]
            key=dict(epic=e,sign=v['sign'],p=v['p'],first=v['first'],d=v['d'],source=label,mode=mode)
            for n in epochs(t,tc,p):
                if mode=='half' and n%2==0 or mode=='third' and n%3==0:
                    continue
                origin=tc+n*p
                q=fit(t[keep],y[keep],sig,origin,v['d'],v['sign'],degree,radius)
                if q is not None:
                    rows.append(dict(cycle=n,**q))
                    windows.append(dict(**key,cycle=n,**q))
            results.append(dict(**key,**aggregate(rows)))
    return results,windows,rot


if __name__=='__main__':
    src.authorize(sys.argv[1])
    a=pd.read_csv(DEST/'leaders.csv')
    rows=[];events=[];rotation=[]
    for i,r in a.iterrows():
        summary,ev,rot=evaluate(int(r.epic),r)
        rows+=summary;events+=ev;rotation+=rot
        print(int(r.epic),int(r.sign),round(r.p,5),round(r.rating,3),*[round(s.get('z',np.nan),2)for s in summary if s['mode'] in ('ordinary','reset_guard')],flush=True)
    save('stress',rows);save('stress_events',events);save('rotation',rotation)
