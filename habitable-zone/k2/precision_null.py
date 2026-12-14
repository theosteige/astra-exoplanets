"""Conditional C6 phase scramble and common-mode sensitivity on discovery data.

The periodicity statistic is from the original signed FCOR search, before
joint scoring, follow-up fitting, or the public ledger screen. This is an
exploratory check of scale, not an end-to-end false-alarm probability.
"""
import sys
import numpy as np
import pandas as pd
from scipy.signal import find_peaks
from precision_vet import src,SEAL,scan,no_network,summary,scale
from rescued_scan import base
from search import STEP,CAD,KEYS,templates,code,phase,scan as original

EPIC=212513299


def discovery(e):
    c,t,y,m=next(src.curves(e))
    return c,base(t,y)


def grids(r):
    c,b=discovery(r.epic)
    ref=b[0][0]
    size=int(round(np.ptp(b[0])/STEP))+1
    profiles=[]
    for scale_factor in [.48,.68,.94,1.22,1.59,2.05]:
        d=max(CAD*1.45,r.dur_h/24*scale_factor)
        lo=max(r.pmin,r.prg*(d*24/(1.53*r.dur_h))**3)
        hi=min(r.pmax,r.prg*(d*24/(.28*r.dur_h))**3)
        if hi<=lo: continue
        response=templates(b,c,ref,size,d)
        if response is None:continue
        i,j,z,w,support,scatter=response
        full=np.zeros((size,5))
        full[i:j]=np.column_stack([z,w,support,scatter,np.full_like(z,c)])
        indices={}
        for sign in (1,-1):
            series=sign*full[:,0]
            ix=find_peaks(series,height=2.20,distance=max(2,int(.72*d/STEP)))[0]
            ix=ix[(full[ix,2]>.54)&(full[ix,3]<4)]
            if len(ix)>60:ix=np.sort(ix[np.argsort(-series[ix])[:60]])
            indices[sign]=ix
        profiles.append((d,lo,hi,full,indices))
    return ref,size,profiles


def scan_order(profiles,ref,order):
    # Preserve each original list of local matched-filter peaks. Reordering
    # creates no artificial light-curve discontinuities at which to seed peaks.
    reverse=np.argsort(order)
    out=np.zeros((2,2),float)
    for d,lo,hi,orig,indices in profiles:
        full=np.ascontiguousarray(orig[order])
        for m,sign in enumerate((1,-1)):
            ix=np.ascontiguousarray(np.sort(reverse[indices[sign]]),'i4')
            if len(ix)<2:continue
            scores=np.zeros((20,len(KEYS)))
            code().scan_k2(full.ctypes.data,len(full),ix.ctypes.data,len(ix),ref,STEP,d,lo,hi,
                           float(sign),10,scores.ctypes.data)
            for idx,minimum in enumerate((3,5)):
                out[m,idx]=max(out[m,idx],np.max(scores[scores[:,6]>=minimum,0],initial=0.))
    return out


def shuffles():
    r=src.roster()[EPIC]
    ref,size,profiles=grids(r)
    base_order=np.arange(size)
    identity=scan_order(profiles,ref,base_order)
    raw=original([discovery(r.epic)],r,ns=60,top=10)
    target=max(v['rank_score']for v in raw if v['sign']>0 and abs(v['period']-16.00282042)<.001)
    assert abs(target-identity[0,0])<1.e-6 and abs(target-identity[0,1])<1.e-6
    print('Observed',target,identity,flush=True)
    rng=np.random.default_rng(212513299)
    rows=[]
    for nblocks in (72,24):
        blocks=np.array_split(base_order,nblocks)
        for i in range(1025):
            if i==0:
                scores=identity
            else:
                order=np.concatenate([blocks[k]for k in rng.permutation(nblocks)])
                scores=scan_order(profiles,ref,order)
            rows.append(dict(blocks=nblocks,days=size*STEP/nblocks,draw=i,threshold=target,
                             dim3=scores[0,0],dim5=scores[0,1],bright3=scores[1,0],bright5=scores[1,1]))
        sub=pd.DataFrame(rows[-1024:])
        print(nblocks,(sub[['dim3','dim5','bright3','bright5']]>=target).sum().to_dict(),flush=True)
    scan.save('C6_scrambles',rows)


def common():
    g=pd.read_csv(scan.DEST/'leaders.csv')
    v=g[(g.epic==EPIC)&(g.sign==1)&(g.p<20)].iloc[0]
    rows=[];events=[]
    _,target,_,_=next(src.curves(EPIC))
    for e,r in src.roster().items():
        if r.control or r.train[0]!=6:continue
        z=np.load(src.source(e,6)[0]);t=z['t'];f=z['f'];q=z['q']
        # Align nearest K2 sampling times instead of assuming identical
        # target-dependent barycentric corrections over the campaign.
        j=np.clip(np.searchsorted(t,target),1,len(t)-1)
        j-=abs(target-t[j-1])<abs(target-t[j])
        mapped=abs(target-t[j])<.45*CAD
        keep=mapped&(q[j]==0)
        assert len(np.unique(j[keep]))==np.sum(keep)
        y=(f[j[keep]]/np.median(f[j[keep]])-1.)*1.e6
        x=target[keep]
        key=dict(epic=e,reference=(e==EPIC),nmatch=len(x),maxshift_s=max(abs(t[j[keep]]-x))*86400.)
        a,b=summary(key,v,x,y,scale(x,y))
        rows.append(a);events+=b
    assert len(rows)==5
    scan.save('C6_peers',rows);scan.save('C6_peer_events',events)


def population():
    inventory=pd.read_csv(scan.DEST/'inventory.csv')
    rows=[]
    for e in inventory.loc[(inventory.status=='available')&inventory.control.isna(),'epic']:
        r=src.roster()[e];assert not r.control
        c,b=discovery(e)
        hits=original([(c,b)],r,ns=60,top=10) if b else []
        for s in (1,-1):
            for minimum in (3,5):
                selected=[v for v in hits if v['sign']==s and v['nev']>=minimum]
                key=dict(epic=e,sign=s,minimum=minimum)
                if selected:
                    key.update(max(selected,key=lambda v:v['rank_score']))
                rows.append(key)
    assert len(rows)==217*4
    scan.save('C6_population',rows)


if __name__=='__main__':
    sys.addaudithook(no_network)
    src.authorize(SEAL)
    common()
    shuffles()
    population()
