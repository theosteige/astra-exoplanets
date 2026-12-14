"""Masked, two-visit K2 signed clock search and conditional sensitivity checks."""
from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
from drift_access import verify,authorize,tables,visit,PLAN,OUT,store
from drift_inventory import emit
from drift_kernel import observables,series,mask
from imaged_kernel import search,locate,profile,width,CAD,phase,STEP

MODES=('main','wide','tight','pdc')


def measurements(r):
    windows=tables()[-1]
    windows=list(windows[windows.epic==r.epic].itertuples())
    return [(c,observables(r.epic,c,visit(r.epic,c),windows))for c in map(int,r.campaigns.split())],windows


def pieces(arr,mode='main',ctl=False,inj=None):
    return [(c,series(s,mode,ctl,inj))for c,s in arr]


def fixed(q,p,e,d,sg):
    items=[s for _,s in q if s is not None]
    if not items:return dict(n=0,z=0.,depth=np.nan)
    a=locate(items,p,e,d)
    return dict(n=a['n'],z=sg*a['z'],depth=sg*a['depth'])


def positives():
    x,c,_,windows=tables()
    z=pd.concat([c,x[x.role=='known_inner']],ignore_index=True)
    records=[]
    for r in z.itertuples():
        obs,blocks=measurements(r)
        for mode in MODES:
            dates=pieces(obs,mode,True)
            for w in blocks:
                if w.role!='catalog'or w.default!=1:continue
                for sign in (1,-1):
                    q=fixed(dates,w.period,w.epoch,w.duration,sign)
                    records.append(dict(epic=r.epic,tid=r.tid,role=r.role,planet=w.source,
                          mode=mode,sign=sign,period=w.period,epoch=w.epoch,duration=w.duration,**q))
        print('Control',r.epic,[(v['planet'],round(v['z'],3))for v in records
                                  if v['epic']==r.epic and v['sign']==1 and v['mode']=='main'],flush=True)
    output=pd.DataFrame(records)
    assert output.planet.nunique()==23 and len(output)==23*2*len(MODES)
    emit(OUT/'known.csv',output)


def revisit(r,views,hit):
    z=hit['sign'];p=hit['period'];e=hit['epoch'];d=hit['duration']
    rows=[];rank={}
    for mode,group in views.items():
        observed=[]
        for c,s in group:
            if s is None:continue
            if not hasattr(s,'profile_cache'):s.profile_cache={}
            if d not in s.profile_cache:s.profile_cache[d]=profile(s,d)[1]
            values=s.profile_cache[d]
            for k in range(int(np.ceil((s.t[0]-e)/p)),int(np.floor((s.t[-1]-e)/p))+1):
                t=e+k*p
                idx=int(round((t-s.t[0])/STEP))
                if idx<0 or idx>=len(values):continue
                zz,w=values[idx].copy()
                core=abs(s.t-t)<.5*d
                inside=int(sum(core))
                full=np.r_[t-.5*d,s.t[core],t+.5*d]
                gap=np.max(np.diff(full))/CAD
                near=abs(s.t-t)<d
                motion=np.max(np.hypot(np.diff(s.u[near]),np.diff(s.v[near])))if near.sum()>1 else np.nan
                frac=np.nan if not inside else np.mean(-z*s.y[core]>0.)
                out=dict(epic=r.epic,sign=z,p=p,first=e,d=d,mode=mode,campaign=c,cycle=k,tc=t,
                    n=inside,gap=gap,jump=motion,raw_fraction=frac,usable=w>0.,
                    min_eff=np.min(s.neff[core])if inside else np.nan,
                    farthest=np.max(s.extrap[core])if inside else np.nan,z=zz*z,err=1./w if w>0. else np.nan,
                    depth=zz*z/w if w>0. else np.nan)
                rows.append(out)
                if w>0.:observed.append(out)
        hit_summary=dict(n=len(observed),both=len(set(v['campaign']for v in observed))==2,z=0.,drop=0.,depth=np.nan,
                         z5=0.,z18=0.,floor=np.nan,spread=np.nan,stable=0,reset=0)
        if observed:
            j=np.array([v['campaign']for v in observed])
            h=np.array([v['z']for v in observed]);w=np.array([1./v['err']for v in observed])
            def comb(use):
                if not np.any(use):return 0.
                return np.sum(h[use]*w[use])/np.linalg.norm(w[use])
            depth=h@w/(w@w)
            keep=np.array([v['gap']<2.8 and v['n']>=3 and v['jump']<.30 for v in observed])
            hit_summary.update(z=h@w/np.linalg.norm(w),depth=depth,z5=comb(j==5),z18=comb(j==18),
               drop=min(comb(np.arange(len(h))!=i)for i in range(len(h))),floor=np.min(h),
               spread=np.sqrt(np.sum((h-w*depth)**2)/max(1,len(h)-1)),stable=comb(keep),reset=int(sum(~keep)))
        rank.update({mode+'_'+label:value for label,value in hit_summary.items()})
    return rank,rows


def native():
    x=tables()[0]
    groups={k:[]for k in ('inventory','clock','grid','diagnostics','events','outcome')}
    for r in x.itertuples():
        if not np.isfinite(r.blend):r=r._replace(blend=.05)
        obs,blocks=measurements(r)
        key=dict(epic=r.epic,tid=r.tid,role=r.role)
        views={mode:pieces(obs,mode)for mode in MODES}
        for mode,group in views.items():
            for c,s in group:
                entry=dict(**key,campaign=c,mode=mode,available=s is not None,blocks=len(blocks))
                if s is not None:entry.update(n=len(s.t),fraction=s.fraction,scatter=s.sig,model=s.sigma_roll,clipped=s.removed)
                groups['inventory'].append(entry)
        if any(s is None for c,s in views['main']):
            groups['outcome']+=[dict(**key,sign=sg,status='inadequate',tested=0,review=0,robust=0)for sg in (1,-1)]
            print('Insufficient',r.epic,flush=True)
            continue
        a,b=[s for c,s in views['main']]
        hits,grid=search(r,[a],[b])
        groups['grid']+=[dict(**key,**g)for g in grid]
        for sg in (1,-1):
            selected=[h for h in hits if h['sign']==sg]
            survivors=0
            for h in selected:
                groups['clock'].append(dict(**key,**h))
                if not h['review'] and h['order']>3:continue
                test,events=revisit(r,views,h)
                # Secondary checks can only remove preferred clocks.
                good=(h['review'] and test['main_both']and test['main_stable']>=5.
                   and test['main_floor']>=-1.5 and test['wide_both']and test['wide_z']>=5.5
                   and min(test['wide_z5'],test['wide_z18'])>=1.7 and test['tight_z']>=2.
                   and test['pdc_z']>=-.5 and test['main_spread']<=2.2 and h['radius']<=2.65)
                groups['diagnostics'].append(dict(**key,**h,**test,robust=bool(good)))
                groups['events']+=events
                survivors+=int(good)
            n=sum(v['review']for v in selected)
            groups['outcome'].append(dict(**key,sign=sg,status='searched',tested=len(selected),review=n,robust=survivors))
            if n or sg==1:print('Pass',r.epic,sg,len(selected),n,survivors,flush=True)
    assert len(groups['outcome'])==146
    for k,v in groups.items():
        suffix='.csv.gz' if k in ('clock','events','diagnostics')else '.csv'
        if v:emit(OUT/(k+suffix),pd.DataFrame(v))


def injection_clock(r,parts):
    rng=np.random.default_rng(int(r.epic)+1783)
    for j in range(512):
        p=np.exp(rng.uniform(np.log(r.p_lo),np.log(r.p_hi)))
        e=parts[0][1].t[0]+rng.uniform(.5,p)
        d=.86*width(r,p)
        totals=[int(np.sum(abs(phase(a.t,p,e))<.43*d))for c,a in parts]
        if min(totals)>=3:return j,p,e,d


def blind_sample(x):
    return {r for _,g in x.groupby('role')for r in g.sort_values('epic').epic.iloc[:5]}


def inject():
    x=tables()[0];ids=blind_sample(x)
    records=[]
    for r in x.itertuples():
        if not np.isfinite(r.blend):r=r._replace(blend=.05)
        obs,blocks=measurements(r)
        base=pieces(obs)
        case=injection_clock(r,base)if all(s is not None for c,s in base)else None
        for sg in (1,-1):
            rad=1.6 if r.role in ('primary','secondary')else 2.5
            meta=dict(epic=r.epic,tid=r.tid,role=r.role,radius=rad,sign=sg,blind=r.epic in ids,matched=False,review=False)
            if not case:records.append(dict(**meta,status='no_coverage'));continue
            j,p,e,d=case
            depth=sg*1.e6*(rad/(109.076*r.r))**2/(1.+(r.blend if np.isfinite(r.blend)else .05))
            q=pieces(obs,inj=(p,e,d,depth))
            meta.update(p=p,e=e,d=d,depth=depth,attempt=j)
            if any(s is None for c,s in q):records.append(dict(**meta,status='inadequate'));continue
            f=fixed(q,p,e,d,sg);b=fixed(base,p,e,d,sg)
            meta.update(status='evaluated',z=f['z'],before=b['z'],n=f['n'],n0=b['n'],
                        throughput=(f['depth']-b['depth'])/abs(depth))
            if r.epic in ids:
                a,b=[s for c,s in q]
                hits,grid=search(r,[a],[b])
                last=e+round((b.t[-1]-e)/p)*p
                m=[u for u in hits if u['sign']==sg and abs(u['period']-p)<.003*p
                   and abs(phase(e,u['period'],u['epoch']))<.65*d and abs(phase(last,u['period'],u['epoch']))<.65*d]
                meta.update(matched=bool(m),review=any(u['review']for u in m),best=max([u['z']for u in m],default=np.nan))
            records.append(meta)
        print('Injected',r.epic,[(v.get('n'),round(v.get('z',0.),2),v.get('matched'))for v in records[-2:]],flush=True)
    assert len(records)==146
    emit(OUT/'injections.csv',pd.DataFrame(records))


if __name__=='__main__':
    authorize(sys.argv[1])
    {'controls':positives,'native':native,'inject':inject}[sys.argv[2]]()
