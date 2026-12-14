"""Offline, masked data reuse and local correction for the three-event pass."""
from pathlib import Path
from collections import defaultdict
import json
import numpy as np
import pandas as pd
from scipy.ndimage import minimum_filter1d
from scipy.linalg import solve
from block19_data import authorize,allocation,retrieve_masked,partition,EDGE
from block19_kernel import mad,CAD
from block19_catalog import OUT,read,emit,pin,sha
from fold_rotation import remove
from postblock import verify,SEAL

ROOT=OUT/'clean'
PREVIOUS='3026ba378b770dc3803d65b93f830641a6bb3a1a1a3c8dded903f6c7e0b286fc'


def check(seal):
    authorize(SEAL);verify()
    b=(ROOT/'plan.json').read_bytes()
    assert sha(b)==seal
    q=json.loads(b)
    for name,digest in q['inputs'].items():assert sha(Path(name).read_bytes())==digest
    assert sha((OUT/'challenge/release.json').read_bytes())==PREVIOUS


def groups():
    inventory=read(OUT/'inventory.csv')
    members=allocation();obs=defaultdict(dict)
    for row in inventory.itertuples():
        if not row.complete:
            assert int(row.epic)==246245542
            continue
        r=members[int(row.epic)]
        assert r.train==row.campaign and r.role==row.role
        obs[r.train][r.epic]=(r,row.ordinal)
    assert sum(len(a)for a in obs.values())==256
    return obs


def data(group):
    products={}
    for e,(r,ordinal)in group.items():
        inv,arms=partition(retrieve_masked(e),r)
        assert inv['complete']
        products[e]=(inv,arms)
    return products


def indices(t,u):
    # Match observations that already exist in both arms. No interpolation.
    j=np.clip(np.searchsorted(u,t),1,len(u)-1)
    j-=abs(t-u[j-1])<abs(t-u[j])
    return j,abs(u[j]-t)<.26*CAD


def match(tests,donors):
    # Among same campaign donors choose the median number of matched points.
    # Selection uses only timestamps and is independent of planet phases.
    candidates=[]
    for e,arms in donors.items():
        joint=[indices(t,u)[1] for (t,y),(u,v)in zip(tests,arms,strict=True)]
        if min(map(np.sum,joint))<140:continue
        total=sum(map(np.sum,joint))
        candidates.append((int(total),e,joint))
    if not candidates:return None,None
    _,name,masks=sorted(candidates,key=lambda x:(x[0],x[1]))[len(candidates)//2]
    return name,[(t[m],y[m])for (t,y),m in zip(tests,masks,strict=True)]


def flatten(block):
    t,y=block
    _,z,rot=remove(t,y,np.ones(len(t),dtype=bool))
    sigma=max(10.,mad(np.diff(z)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
    return t,np.ascontiguousarray(z-np.median(z)),sigma,rot


def common(t,other,side):
    # Work with independent held-out-star templates, clipping to retain
    # stellar heterogeneity. A peer contributes only within 0.26 cadence.
    z=[]
    for seq in other.values():
        u,v,s,_=seq[side]
        j,keep=indices(t,u)
        z.append(np.where(keep,np.clip(v[j]/s,-4.,4.),np.nan))
    if len(z)<5:return np.zeros(len(t)),np.ones(len(t))
    z=np.array(z);n=np.sum(np.isfinite(z),axis=0)
    central=np.zeros(len(t))
    ok=n>=5
    central[ok]=np.nanmedian(z[:,ok],axis=0)
    stat=np.abs(np.nansum(np.clip(z,-3.,3.),axis=0))/np.sqrt(np.maximum(n,1))
    tails=np.maximum((z>3).sum(axis=0),(z< -3).sum(axis=0))
    w=np.ones(len(t))
    weak=ok&((stat>=2.65)|(tails>=np.maximum(2.,.10*n)))
    strong=ok&((stat>=3.6)|(tails>=np.maximum(3.,.18*n)))
    w[weak]=.32;w[strong]=.065
    return central,w


def correct(flat,others,side,policy='strict'):
    t,y,s,rot=flat
    common_signal,peer_weight=common(t,others,side)
    missing=np.diff(t)>1.5*CAD
    pre=np.r_[missing,False];post=np.r_[False,missing]
    endpoints=pre|post
    adjacent=minimum_filter1d((~endpoints).astype(float),3,mode='nearest')==0.
    # Nuisance regressors account for repeating roll phase, proximity
    # to either gap endpoint and the measured common trend.
    ix=np.rint((t-t[0])/CAD).astype(int)%12
    cadence=np.eye(12)[ix]
    basis=np.column_stack([cadence,pre,post,adjacent&~endpoints,common_signal])
    ridge=np.diag(np.r_[np.full(12,8.),5.,5.,5.,24.])
    mask=np.ones(len(y))
    for _ in range(4):
        x=basis*mask[:,None]
        beta=solve(x.T@basis+ridge,x.T@y,assume_a='pos')
        beta[-1]=np.clip(beta[-1],0.,2.5*s)
        residual=y-basis@beta
        mask=1./(1.+(residual/(3.7*s))**4)
    residual-=np.median(residual)
    sigma=max(10.,mad(np.diff(residual)[~missing])/np.sqrt(2.))
    if policy not in ('strict','balanced','adaptive'):raise ValueError(policy)
    gap_weight=np.ones(len(t))
    gap_weight[adjacent]=.72 if policy=='strict' else .88
    gap_weight[endpoints]=.18 if policy=='strict' else .58
    if policy=='adaptive':
        # Estimate the extra arm-specific dispersion for each gap side,
        # without using event epochs or favoring dimming over brightening.
        ref=max(10.,mad(residual[~adjacent]))
        for group in (pre,post):
            if group.sum()>=18:
                scale=max(1.,mad(residual[group])/ref)
                nw=np.clip(.72/scale**2,.22,.72)
                gap_weight[group]=np.where(pre[group]&post[group],np.minimum(gap_weight[group],nw),nw)
    w=gap_weight*peer_weight
    spike=np.zeros(len(t),bool)
    spike[1:-1]=(abs(residual[1:-1]-.5*(residual[2:]+residual[:-2]))>5.5*sigma)&(
                 abs(residual[2:]-residual[:-2])<2.9*sigma)&((t[2:]-t[:-2])<2.5*CAD)
    w[spike]=.025
    seq=t,np.ascontiguousarray(np.clip(residual,-8.*sigma,8.*sigma)),np.ascontiguousarray(w),sigma
    return seq,dict(**rot,points=len(t),peers=len(others),before_sigma=s,final_sigma=sigma,
              gap_neighbors=endpoints.sum(),gap_adjacent=adjacent.sum(),spikes=spike.sum(),
              peer_damped=(peer_weight<1).sum(),common_beta=beta[-1],mean_weight=w.mean())
