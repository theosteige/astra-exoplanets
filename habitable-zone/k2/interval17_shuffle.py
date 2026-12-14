"""Additional time randomization diagnostic on three interior cycles.

The original scan always supplies the only allowed candidate. These ranks
can eliminate a provisional recovery but cannot introduce a replacement.
"""
from types import SimpleNamespace as NS
import math
import numpy as np
from scipy.special import ndtr,ndtri
from interval17_plan import expected,FAMILY,STRESS,ALL,ALPHA
from interval17_score import window,project,scatter,shifted
OFFSETS=np.arange(-16,17)
MID=16
N=33**3
def product(h,w):
    v=(h[0,:,None,:]*h[1,None,:,:])*w[None,None,:]
    return (v.reshape(-1,len(w))@h[2].T).reshape(33,33,33)
def scalar(h,w):
    # h: cycle, chosen phase block, common timing index. Require at least
    # two geometrically usable cycles at an index before integrating it.
    return product(h,w)
def rank(u,d):
    n=int(d.sum());x=float(u[MID,MID,MID])
    return int(np.sum(d&(u>=x-1.e-10*max(abs(x),1.))))/n
def likelihood(a,b,q,sg):
    # Include the SAME uninformative pulse component under either hypothesis.
    # Separate positive depths among cycles are a contamination sensitivity,
    # not an extra optimized transit amplitude in the primary statistic.
    z=scatter(sg*b,a);mu=q.depth*np.sqrt(a);sd=math.hypot(q.err,.20*q.depth)
    v=1.+sd*sd*a
    null=np.exp(-.5*z*z)/math.sqrt(2*math.pi)
    pred=np.exp(-.5*(z-mu)**2/v)/np.sqrt(2*math.pi*v)
    pred*=ndtr((q.depth/sd+sg*b*sd)/np.sqrt(v))/ndtr(q.depth/sd)
    tail=.05/(math.pi*4.*(1.+(z/4.)**2))
    return (.95*pred+tail)/(.95*null+tail)
def evaluate_rank(a,b,usable,q,sg):
    w=q.weight
    u=usable.astype(float);miss=1.-u
    R=likelihood(a,b,q,sg)
    R=np.where(usable,R,1.)
    x=scalar(R,w)+(1.-w.sum())
    # If just one cycle is usable, its ratio must be neutral too.
    for k in range(3):
        only=miss.copy();only[k]=R[k]-1.
        x-=product(only,w)
    # Weighted probability of at least 2 observed cycles and all 3.
    n3=product(u,w)
    cov=-2.*n3.copy()
    for k in range(3):
        pair=u.copy();pair[k]=1.
        cov+=product(pair,w)
    anch=(MID,)*3
    matched=(abs(cov-cov[anch])<=.15)&(abs(n3-n3[anch])<=.20)
    near=np.zeros_like(matched);near[8:25,8:25,8:25]=True
    idx=np.arange(33);x0=float(x[anch])
    p=rank(x,np.ones_like(near));sub=rank(x,matched);adj=rank(x,near)
    diag=x[idx,idx,idx]
    assert np.isfinite(x).all()and abs(cov[anch]-np.sum(w*(u[:,MID].sum(axis=0)>=2)))<1.e-9
    exact=float(np.sum(w*(np.where(u[:,MID].sum(axis=0)>=2,R[:,MID].prod(axis=0),1.)))+1.-w.sum())
    assert abs(x0-exact)<1.e-9*max(1.,abs(x0))
    ok=bool(x0>1. and cov[anch]>.05 and p*FAMILY<=ALPHA and matched.sum()>=400 and sub*FAMILY<=.05)
    record=dict(sign=sg,n_combinations=N,score=x0,rank=int(round(p*N)),p=p,adjusted=min(1.,FAMILY*p),stress=min(1.,STRESS*p),
        all_trials=min(1.,ALL*p),matched_n=int(matched.sum()),matched_rank=int(round(sub*matched.sum())),matched_p=sub,
        near_n=int(near.sum()),near_p=adj,simultaneous_rank=int(np.sum(diag>=x0-1.e-10*max(1.,abs(x0)))),
        simultaneous_n=33,supported_mass=float(cov[anch]),all_three_mass=float(n3[anch]),
        control_mass=float(np.mean(cov)),control_three=float(np.mean(n3)),near_mass=float(np.mean(cov[near])),
        far_mass=float(np.mean(cov[~near])),shuffle_pass=ok)
    return record
def score(s,q,base=0.,detail=False):
    width=q.period/2.-1.2
    c=expected(q,base=base)[:,1:4];offsets=OFFSETS*width/16.
    assert c.shape==(len(q.k),3) and width>0
    # Disjoint cycle spans, even at opposite ends of each phase axis.
    block=c.T[:,None,:]+offsets[None,:,None]
    assert np.min(block[1:,0,0]-block[:-1,-1,-1])>2.*max(.31,4.*q.duration)
    A=np.zeros_like(block);B=A.copy();good=A.astype(bool)
    for j,tc in enumerate(block):
        w=window(s,tc,q.duration)
        a,b=project(w,s.f,s.sf,s.rf)
        A[j]=a.reshape(tc.shape);B[j]=b.reshape(tc.shape)
        good[j]=w.ok.reshape(tc.shape)
    v=[evaluate_rank(A,B,good,q,sg)for sg in (1,-1)]
    rows=[];cells=[]
    for j,n in enumerate(q.cycles[1:4]):
        z=scatter(B[j],A[j]);u=good[j]
        for i in range(33):
            ok=u[i]
            rows.append(dict(cycle=int(n),offset=int(OFFSETS[i]),shift=float(offsets[i]),
                coverage=float(np.sum(q.weight*ok)),energy=float(np.sum(q.weight*A[j,i])),
                conditional_min_z=float(z[i,ok].min())if ok.any()else None,
                conditional_max_z=float(z[i,ok].max())if ok.any()else None,
                conditional_med_z=float(np.median(z[i,ok]))if ok.any()else None))
            if detail:
                for k,d in enumerate(q.k):
                    cells.append(dict(cycle=int(n),offset=int(OFFSETS[i]),index=int(d),bkjd=block[j,i,k],
                        used=bool(u[i,k]),a=A[j,i,k],b=B[j,i,k]))
    return v,rows,cells
