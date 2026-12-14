"""Post hoc sensitivity of three positive clocks to visible, incompletely covered epochs."""
import json
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor,cho_solve
from clean19_data import ROOT,check,groups,allocation,retrieve_masked,partition,mad,CAD,emit,read
from block19_kernel import phase,shape,centers
from fold_rotation import remove
from postclean import DIGEST


def local(t,y,tc,d,s,degree,width,shorten=None):
    radius=max(.22,d*width)
    use=(abs(t-tc)<=radius)
    if shorten is not None:use&=(t-tc<=shorten)
    x=t[use]-tc;v=y[use]
    h=shape(x,d);core=h>.08
    if sum(core)<2 or h.sum()*CAD/d<.26:return
    before=(x<-.88*d);after=(x>.88*d)
    off=before|after
    if off.sum()<7:return
    v=v-np.median(v)
    b=np.vander(x/radius,degree+1,increasing=True)
    mask=off.copy()
    for k in range(3):
        q=np.linalg.lstsq(b[mask],v[mask],rcond=None)[0];u=v-b@q
        sigma=max(s,mad(u[mask]))
        mask=off&(abs(u)<4.*sigma)
        if mask.sum()<6:return
    keep=mask|~off
    v,x,h,b=v[keep],x[keep],h[keep],b[keep]
    amp=max(0.,sigma**2-s*s)
    cov=s*s*np.eye(len(x))+amp*np.exp(-abs(x[:,None]-x[None,:])/(.5*d))
    inv=cho_solve(cho_factor(cov),np.eye(len(x)))
    mat=inv@b;normal=b.T@mat
    if np.linalg.cond(normal)>1.e7:return
    k=inv-mat@np.linalg.solve(normal,mat.T)
    w=h@k@h;u=-h@k@v
    if w<=1.e-15:return
    return dict(offset=tc,n_before=before.sum(),n_after=after.sum(),inside=core.sum(),
                area=h.sum()*CAD/(.87*d),depth=u/w,se=w**-.5,z=u/np.sqrt(w),w=w,u=u)


def compute():
    check(DIGEST)
    a=read(ROOT/'audit.csv')
    c=a[(a.sign==1)&a.supported]
    assert set(c.epic)=={'211696213','248437796','201696652'}
    info=[];rows=[];controls=[]
    for r in c.itertuples():
        ep=int(r.epic);inv,arms=partition(retrieve_masked(ep),allocation()[ep])
        p,e,d=r.period,r.epoch,r.duration
        for side,(t,y)in zip('LR',arms,strict=True):
            ok=(abs(phase(t,p,e))>d+.5*CAD)&(abs(phase(t,p,e+p*.5))>d+.5*CAD)
            short,drift,rot=remove(t,y,ok)
            b=dict(epic=ep,arm=side)
            info.append(dict(**b,period=p,epoch=e,duration=d,period_rot=p/rot['short_period'],**rot))
            for model,resid in [('original',y),('harmonic',short),('drifting',drift)]:
                s=max(10.,mad(np.diff(resid)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
                for tc in centers(t[0],t[-1],p,e):
                    cycle=round((tc-e)/p)
                    for degree in (1,2):
                        for width in (3.6,5.,7.):
                            result=local(t,resid,tc,d,s,degree,width)
                            if not result:continue
                            rows.append(dict(**b,cycle=cycle,model=model,degree=degree,width=width,**result))
                    if ep==211696213 and cycle==1:
                        # Use an identically truncated, linear prediction window
                        # across this arm to check edge forecast calibration.
                        trim=t[-1]-tc
                        for center in np.arange(t[0]+5*d,t[-1]-.3,5*CAD):
                            if abs(phase(center,p,e))<6*d:continue
                            z=local(t,resid,center,d,s,1,5.,trim)
                            if z is not None:controls.append(dict(model=model,**z))
    table=pd.DataFrame(rows);reference=pd.DataFrame(controls);meta=pd.DataFrame(info)
    emit(ROOT/'extrapolation.csv',table)
    emit(ROOT/'edge_reference.csv.gz',reference)
    emit(ROOT/'rotation.csv',meta)
    summary=[]
    for (ep,model,degree,width),g in table.groupby(['epic','model','degree','width']):
        extra=(g.n_before<3)|(g.n_after<3)
        z=lambda q:q.u.sum()/np.sqrt(q.w.sum())if len(q)else np.nan
        other=g[~extra]
        penalty=np.nan
        if len(other)>1 and extra.any():
            h=g[extra]
            penalty=(other.u.sum()/other.w.sum()-h.u.sum()/h.w.sum())/np.sqrt(1./other.w.sum()+1./h.w.sum())
        summary.append(dict(epic=ep,model=model,degree=degree,width=width,n=len(g),nominal=z(other),
                            truncated=z(g[extra]),contrast=penalty,combined=z(g)))
    q=pd.DataFrame(summary)
    emit(ROOT/'edge_stats.csv',q)
    print(meta[['epic','arm','period','short_period','period_rot','power']].round(5).to_string(index=False))
    print(q[q.epic==211696213].round(3).to_string(index=False))
    print('Synthetic truncations at real off-epoch samples')
    for model,g in reference.groupby('model'):
        print(model,len(g),'median',np.median(g.z),'mad',mad(g.z),'std',np.std(g.z))
    print('All clocks')
    print(q[(q.degree==1)&(q.width==5.)].round(3).to_string(index=False))


if __name__=='__main__':compute()
