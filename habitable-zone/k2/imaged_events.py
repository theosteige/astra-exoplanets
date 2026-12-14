"""Exploratory checks using only approved discovery sectors and the original K2SFF visits."""
from pathlib import Path
from types import SimpleNamespace
import sys
import numpy as np
import pandas as pd
from imaged_access import authorize,read,emit,PLAN,RESULTS
from imaged_pipeline import source,catalog,CAD,phase,template
from imaged_kernel import mad


def local_fit(t,y,dt,c,d,P,sign,known):
    half=max(3.3*d,.29)
    use=abs(t-c)<=half
    y=y[use]*sign
    t=t[use]
    ans={'coverage':len(t)}
    if not len(t):return ans
    x=(t-c)/half
    a=template(t,P,c,d,dt)
    inside=a>.18
    left=x<-.65*d/half;right=x>.65*d/half
    unmasked=np.ones(len(y),bool)
    for name,per,center,dur in known:
        unmasked&=abs(phase(t,per,center))>.72*dur+.5*dt
    near=np.min(abs(t-c))
    neighbors=np.where(abs(t-c)<=d)[0]
    gap=max(np.diff(t[neighbors]),default=np.nan)
    ans.update(core=int(inside.sum()),left=int(sum(left)),right=int(sum(right)),nearest=near,
               gap_cad=gap/dt,area=float(np.sum(a)*dt/d),masked=int(sum(inside&~unmasked)),
               raw_core=' '.join(f'{u:.0f}'for u in y[inside]))
    if not inside.any()or min(sum(left),sum(right))<4:return ans
    floor=max(8.,mad(np.diff(y)[np.diff(t)<1.6*dt])/np.sqrt(2.))
    if not np.isfinite(floor):return ans
    for label,order in [('linear',1),('quad',2)]:
        w=np.ones(len(y))
        design=np.column_stack([x**k for k in range(order+1)]+[-a])
        for j in range(4):
            A=design.T*w
            normal=A@design
            if np.linalg.cond(normal)>1e6:break
            cov=np.linalg.inv(normal)
            beta=cov@(A@y)
            resid=y-design@beta
            scatter=max(floor,mad(resid))
            if j<3:w=np.minimum(1.,2.5*scatter/np.maximum(1.,abs(resid)))
        else:
            depth=beta[-1];unc=np.sqrt(cov[-1,-1])*scatter
            fit=design[:,:-1]@beta[:-1]
            drops=fit-y
            score=drops[inside]
            lever=((design@cov)*design).sum(axis=1)*w
            diff=cov[-1]@A*resid/(1.-lever)
            ans.update({label+'_depth':depth,label+'_unc':unc,label+'_snr':depth/unc,
                        label+'_worst':np.min((depth-diff)[inside]),label+'_core_fraction':np.mean(score>0.),
                        label+'_median':np.median(score),label+'_sigma':scatter,label+'_rms':np.std(score),
                        label+'_relative':' '.join(f'{v:.0f}'for v in score)})
    return ans


def run(digest):
    authorize(digest)
    scores=read(RESULTS/'scores.csv.gz')
    h=scores[scores.review].copy().reset_index(drop=True)
    stars=read(PLAN/'sample.csv')
    normal={s.epic:source(s)for s in stars.itertuples()}
    records=[]
    for s in stars.itertuples():
        rows=h[h.epic==s.epic];known=list(catalog(s))
        if not len(rows):continue
        info=['C'+str(int(s.train))]+['S'+k for k in s.main.split()]
        for mode,arr in [('primary',normal[s.epic]),('SAP',source(s,True))]:
            for j,(t,y,dt)in enumerate(arr):
                if not j and mode=='SAP':continue
                for q in rows.itertuples():
                    e,p=q.epoch,q.period
                    for k in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
                        c=e+k*p
                        meta=dict(epic=s.epic,clock=q.Index,period=p,center=c,duration=q.duration,sign=q.sign,
                                  source=info[j],mode=mode,kind='target',other=s.epic)
                        records.append(dict(**meta,**local_fit(t,y,dt,c,q.duration,p,q.sign,known)))
                        if mode=='SAP':continue
                        for a in stars.itertuples():
                            if a.epic==s.epic:continue
                            channels=['C'+str(int(a.train))]+['S'+w for w in a.main.split()]
                            if info[j]not in channels:continue
                            tt,yy,dd=normal[a.epic][channels.index(info[j])]
                            vals=local_fit(tt,yy,dd,c,q.duration,p,q.sign,list(catalog(a)))
                            records.append(dict(**{**meta,'kind':'control','other':a.epic},**vals))
    emit(RESULTS/'events.csv.gz',pd.DataFrame(records))
    print('Signed review clocks',len(h),'events and contemporaneous comparisons',len(records))


if __name__=='__main__':run(sys.argv[1])
