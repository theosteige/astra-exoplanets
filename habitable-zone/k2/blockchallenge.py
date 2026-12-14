"""Adversarial follow-up on the previously assigned censored discovery arms only."""
from pathlib import Path
from collections import defaultdict
import json,sys
import numpy as np
import pandas as pd
from block19_data import authorize,allocation,retrieve_masked,partition
from block19_catalog import DEST,OUT,read,emit,pin,sha
from block19_kernel import centers,calibrated,base,phase,mad,shape,STEP,CAD
from block19_contrast import local
from fold_rotation import remove
from postblock import SEAL,verify

ROOT=OUT/'challenge'
WIDTHS=np.array([.036,.050,.070,.098,.137,.192,.270])


def load_data():
    data=defaultdict(dict);lookup=allocation()
    for e,r in lookup.items():
        if r.role!='discovery':continue
        rec,arms=partition(retrieve_masked(e),r)
        if rec['complete']:data[r.train][str(e)]=(rec,arms)
    assert sum(map(len,data.values()))==244
    return data


def ensemble(records):
    """Signed duration profiles for same-campaign, already masked peers."""
    out={}
    for e,(row,arms)in records.items():
        seq=[base(*arm)for arm in arms]
        if any(v is None or len(v[0])<=100 for v in seq):continue
        z={}
        for iw,d in enumerate(WIDTHS):
            u=calibrated(seq,d)
            if u is not None:z[iw]=np.where(u[:,1]>0,u[:,0],np.nan).astype('f')
        out[e]=(seq[0][0][0],z)
    return out


def neighbors(profiles,epic,center,d,sign):
    """Compare the fixed center to nearby times on exactly the same peer set."""
    iw=np.argmin(abs(np.log(d/WIDTHS)))
    grid=WIDTHS[iw]
    steps=np.r_[0,np.arange(3,47),np.arange(-3,-47,-1)]
    t=center+grid*steps
    local=[];names=[]
    for name,(start,z)in profiles.items():
        if name==epic or iw not in z:continue
        ix=np.rint((t-start)/STEP).astype(int)
        if not 0<=ix[0]<len(z[iw]):continue
        if not np.isfinite(z[iw][ix[0]]):continue
        inside=(ix>=0)&(ix<len(z[iw]))
        a=np.full(len(t),np.nan);a[inside]=sign*z[iw][ix[inside]]
        local.append(a);names.append(name)
    if not local:
        return dict(peers=0,available=False,common=False,synchronous=False)
    mat=np.array(local)
    n=np.sum(np.isfinite(mat),axis=0)
    stacked=np.nansum(np.clip(mat,-3.,3.),axis=0)/np.sqrt(np.maximum(1,n))
    pos=np.sum(mat>=3.,axis=0);neg=np.sum(mat<=-3.,axis=0)
    keep=(n>=.75*n[0])&(steps!=0)
    off=keep.sum()
    rank=(1.+np.sum(stacked[keep]>=stacked[0]))/(1.+off)
    inv=(1.+np.sum(stacked[keep]<=stacked[0]))/(1.+off)
    rank_count=(1.+np.sum(pos[keep]>=pos[0]))/(1.+off)
    available=n[0]>=5 and off>=30
    # Wide-field contamination is a rejection signal, never a localization.
    red=available and ((stacked[0]>=3.5 and rank<.05)or(pos[0]>=3 and rank_count<.05))
    linked=(mat[:,0]>=4.)
    return dict(peers=n[0],available=available,off=off,width=grid,
                z_peer=stacked[0],p_peer=rank,p_peer_reverse=inv,p_counts=rank_count,plus3=pos[0],minus3=neg[0],
                top=mat[:,0].max(),opposite=(-mat[:,0]).max(),common=red,synchronous=linked.any(),
                linked_epics=' '.join(np.asarray(names)[linked]))


def morphology(t,y,tc,d,sign):
    # Use a fit independent of the event template. Flare shoulders can
    # imitate a dip after the local polynomial is optimized.
    sigma=max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])*2.**-.5)
    i,j=np.searchsorted(t,[tc-5.2*d,tc+5.2*d])
    x=t[i:j]-tc;z=-sign*y[i:j]
    if len(x)<10:return dict(valid=False)
    far=abs(x)>=2.5*d
    if far.sum()<4:return dict(valid=False)
    z=z-np.median(z[far])
    sd=max(sigma,mad(z[far]))
    h=shape(x,d);core=h>.10
    if core.sum()<2:return dict(valid=False)
    z0=(z@h)/(np.linalg.norm(h)*sd)
    wing=(abs(x)>.70*d)&(abs(x)<2.25*d)
    peak=(-z[wing]/sd).max() if wing.any()else 0.
    shift=np.r_[np.linspace(-1.95,-.68,10),np.linspace(.68,1.95,10)]
    offset=np.tile(shift,4)*d
    jitter=np.repeat([.44,.75,1.,1.35],len(shift))*d
    shape2=shape(x[None,:]-offset[:,None],jitter[:,None])
    norm=np.linalg.norm(shape2,axis=1)
    other=-(shape2@z)/np.maximum(norm,.10)/sd
    anti=np.argmax(other)
    return dict(valid=True,z_direct=z0,anti=other[anti],anti_shift=offset[anti]/d,
                peak_wing=peak,n_core=core.sum(),core_strength=np.sum(z[core]>sd),
                dip_samples=np.sum(z[core]>0),core_share=(h[core]**2).max()/(h@h))


def competition(a,blocks,profile,epi,labels):
    """No recentering or tuning. Stress both polarities identically."""
    p=a['period'];e=a['epoch'];d=a['duration'];sign=a['sign']
    trials=defaultdict(list);fit=[];diagnostics=[];periods=[]
    for side,(t,y) in zip('LR',blocks,strict=True):
        keep=(abs(phase(t,p,e))>d+.5*CAD)&(abs(phase(t,p,e+p*.5))>d+.5*CAD)
        short,drift,info=remove(t,y,keep)
        periods.append(dict(**labels,arm=side,**info))
        trials['fixed'].append((t,short));trials['drift'].append((t,drift))
    for family,b in trials.items():
        stat,details=local(a,b,1,3.75,labels)
        fit.append(dict(**stat,model=family))
        if family!='drift':continue
        for event in details:
            if not event['used']:continue
            t,y=b['LR'.index(event['arm'])]
            center=event['center']
            peer=neighbors(profile,epi,center,d,sign)
            morph=morphology(t,y,center,d,sign)
            diagnostics.append(dict(**event,**peer,**morph))
        for frac,group in ((.5,'halfway'),(1./3.,'third_1'),(2./3.,'third_2')):
            other=dict(a,epoch=e+p*frac)
            stat,_=local(other,b,1,3.75,labels)
            fit.append(dict(**stat,model=group))
    return fit,periods,diagnostics


def assess(fits,events,labels):
    use=fits[:2]
    assert [q['model']for q in use]==['fixed','drift']
    n=min(q['n']for q in use)
    z=min(q['z']for q in use);drop=min(q['drop']for q in use)
    core=min(q['core']for q in use)
    supported=bool(events) and all(q['valid']for q in events)
    active=any(q['common']for q in events)
    tied=any(q['synchronous']for q in events)
    available=bool(events) and all(q['available']for q in events)
    wing=any(q['valid']and max(q['peak_wing'],q['anti'])>=max(4.,.8*q['z_direct'])for q in events)
    positive=bool(supported and all(q['z_direct']>.25 and q['dip_samples']>=2 for q in events if q['z']>=2.5))
    direct=sum(q['z_direct']for q in events)/np.sqrt(len(events)) if supported else np.nan
    alt=max([abs(v['z'])for v in fits[2:] if v['n']>=2]or [np.nan])
    drift=all(q['left']>=2.5 and q['right']>=2.5 and q['chi']<2.25
        and (not np.isfinite(q['odd'])or abs(q['odd'])<3.1)for q in use)
    robust=drift and n>=2 and core>=3.5 and z>=(7.25 if n==2 else 6.65)and drop>=(4.10 if n==2 else 3.65)
    inspect=robust and positive and direct>=4.7 and not wing and not active
    return dict(**labels,n_min=n,z_min=z,drop_min=drop,core_min=core,robust=robust,
                assessed=supported,positive=positive,direct=direct,wing=wing,eligible_peers=available,
                peer_anomaly=active,one_link=tied,rival_abs_z=alt,inspect=inspect)


def run(digest):
    authorize(SEAL);verify()
    payload=(ROOT/'plan.json').read_bytes()
    assert sha(payload)==digest
    q=json.loads(payload)
    for name,h in q['inputs'].items():assert sha(Path(name).read_bytes())==h
    rows=read(OUT/'eligibility.csv')
    assert len(rows)==622
    tables=defaultdict(list)
    arms=load_data();elected=set()
    for campaign,records in arms.items():
        group=rows[rows.epic.isin(records)]
        if not len(group):continue
        print('Campaign',campaign,'profiles',len(records),'cases',len(group),flush=True)
        profiles=ensemble(records)
        for a in group.to_dict('records'):
            e=a['epic']
            labels={k:a[k]for k in ('epic','sign','mode','rank')}
            key=tuple(labels.values());assert key not in elected
            elected.add(key)
            stats,rotation,events=competition(a,records[e][1],profiles,e,labels)
            verdict=assess(stats,events,labels)
            if verdict['inspect']:print('inspect',labels,round(a['period'],7),verdict['z_min'],flush=True)
            for key,values in [('fit',stats),('rotation',rotation),('events',events),('review',[verdict])]:
                tables[key].extend(values)
    assert len(elected)==len(rows)
    hashes={}
    for name,records in tables.items():
        path=ROOT/(name+'.csv.gz');emit(path,pd.DataFrame(records));hashes[str(path)]=sha(path.read_bytes())
    pin(ROOT/'outcomes.json',(json.dumps(dict(protocol=digest,products=hashes),indent=2)+'\n').encode())


if __name__=='__main__':run(sys.argv[1])
