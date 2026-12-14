"""Joint K2 and TESS discovery, calibration, and an explicit alias catalog."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from relay_access import PLAN,OUT,authorize,existing,roster,known,read,emit,target,D
from relay_kernel import CAD,TESS,rank,stress,alias_grid,locate,prepare,phase,width,template
from imaged_events import local_fit


def ppm(y):return (y/np.median(y)-1.)*1.e6


def calibrate(root):
    records=[]
    k=read(PLAN/'known.csv')
    for e in sorted(set(k.epic)):
        (t,y),fc,ss,info=existing(e,5)
        parts=[prepare(t,y,CAD)]
        for w in k[k.epic==e].itertuples():
            result=locate(parts,w.period,w.epoch,w.duration)
            for sign in (1,-1):
                records.append(dict(mission='K2',star=e,planet=w.source,visits=1,p=w.period,t=w.epoch,
                     d=w.duration,sign=sign,z=sign*result['z'],n=result['n'],depth=sign*result['depth']))
    q=read(D/'imaged/controls.csv')
    for tic,star in q.groupby('tic'):
        parts=[prepare(t,ppm(p),TESS)for k,(t,p,s,n)in known(root,int(tic))]
        for w in star.itertuples():
            e=w.pl_tranmid-2454833.;d=w.pl_trandur/24.
            result=locate(parts,w.pl_orbper,e,d)
            for sign in (1,-1):
                records.append(dict(mission='TESS',star=tic,planet=w.pl_name,visits=len(parts),p=w.pl_orbper,t=e,
                     d=d,sign=sign,z=sign*result['z'],n=result['n'],depth=sign*result['depth']))
    assert len(records)==26
    emit(OUT/'controls.csv',pd.DataFrame(records))
    print('Known',[(a['planet'],round(a['z'],2))for a in records if a['sign']==1],flush=True)


def get(r):
    (t,y),fc,ss,info=existing(r.epic,6)
    (u,p,s,n),meta=target(int(r.tid),r.sector)
    assert info['campaign']==6 and meta['sector']==r.sector
    assert (2384.<t[0]<2410.)and 2400.<t[-1]<2468. and u[0]>4300.
    data=dict(mix=(t,y,CAD),fc=(fc[0][1],fc[0][2],CAD),ss=(ss[0][1],ss[0][2],CAD),
              pdc=(u,ppm(p),TESS),sap=(u,ppm(s),TESS))
    return data,fc[0][4]


def clean(piece,inj=None):
    t,y,dt=piece
    if inj is not None:
        p,e,d,a=inj
        y=y-(1.+y*1.e-6)*a*template(t,p,e,d,dt)
    return prepare(t,y,dt)


def candidate(r,data,reset,output):
    key=dict(epic=r.epic,tid=r.tid,sector=r.sector)
    clean_data={name:clean(triple)for name,triple in data.items()}
    if any(v is None for v in clean_data.values()):
        for sg in (1,-1):output['signed_index'].append(dict(**key,sign=sg,status='inadequate',retained=0,review=0,stress=0))
        return
    for mode,a in clean_data.items():
        output['inventory'].append(dict(**key,mode=mode,n=len(a.t),first=a.t[0],last=a.t[-1],sigma=a.sig,removed=a.removed))
    views={label:[clean_data[k],clean_data[t]]for label,k,t in [('main','mix','pdc'),('fcor','fc','pdc'),
           ('sff','ss','pdc'),('sap','mix','sap')]}
    hits,grid=rank(r,views['main'])
    output['grid']+=[dict(**key,**h)for h in grid]
    for sign in (1,-1):
        selected=[h for h in hits if h['sign']==sign]
        passes=0
        for i,h in enumerate(selected):
            num=dict(**key,index=i)
            output['clocks'].append(dict(**num,**h))
            if h['order']>4 and not h['review']:continue
            check,traces,main=stress(h,views,reset)
            passes+=int(check['stress_pass'])
            output['diagnostics'].append(dict(**num,**h,**check))
            for event in traces:
                rows=dict(**num,sign=sign,p=h['period'],t=h['epoch'],d=h['duration'],**event)
                if event['observable']:
                    a=views[event['mode']][int(event['mission']=='TESS')]
                    local=local_fit(a.t,a.y,a.cad,event['tc'],h['duration'],h['period'],sign,[])
                    rows.update({'local_'+k:v for k,v in local.items()})
                output['events'].append(rows)
            if h['order']==1 or h['review']:
                for alt in alias_grid(r,views['main'],h,main):
                    output['alternatives'].append(dict(**num,sign=sign,seed_period=h['period'],**alt))
        entry=dict(**key,sign=sign,status='searched',retained=len(selected),review=sum(h['review']for h in selected),
           stress=passes,max_z=max((h['z']for h in selected),default=0.))
        print('Index',entry,flush=True)
        output['signed_index'].append(entry)


def discovery():
    x=roster()[0]
    output={name:[]for name in ('signed_index','inventory','grid','clocks','diagnostics','events','alternatives')}
    for r in x.itertuples():
        data,flags=get(r)
        candidate(r,data,flags,output)
    assert len(output['signed_index'])==4
    for name,rows in output.items():
        if rows:emit(OUT/(name+('.csv.gz'if name in ('events','alternatives')else '.csv')),pd.DataFrame(rows))


def choices(r,data):
    # Times and availability only. Unconditional random draws are preserved,
    # then extend the set only if two cross-instrument examples are missing.
    k,t=data['mix'][0],data['pdc'][0]
    rng=np.random.default_rng(int(r.epic)+8091)
    successes=0
    for j in range(384):
        p=np.exp(rng.uniform(np.log(1.02*r.prv),np.log(.98*r.pem)))
        e=k[0]+rng.uniform(0.,p)
        d=.86*width(r,p)
        support=[int(np.sum(abs(phase(a,p,e))<.42*d))for a in (k,t)]
        both=support[0]>=3 and support[1]>=7
        blind=both and successes<2
        successes+=int(both)
        yield dict(p=p,e=e,d=d,k=j,fixed_budget=j<12,n_k=support[0],n_t=support[1],visible=both,blind=blind)
        if j>=11 and successes>=2:break


def inject():
    records=[]
    for r in roster()[0].itertuples():
        data,_=get(r)
        raw=[data['mix'],data['pdc']]
        base=[clean(piece)for piece in raw]
        for q in choices(r,data):
            p,e,d=q['p'],q['e'],q['d']
            null=locate(base,p,e,d)
            for radius in (1.6,2.5):
                for sign in (1,-1):
                    amp=sign*1.e6*(radius/(r.r*109.076))**2/(1.+r.blend)
                    key=dict(epic=r.epic,tid=r.tid,sign=sign,radius=radius,amplitude=amp,**q)
                    parts=[clean(a,(p,e,d,amp))for a in raw]
                    if any(v is None for v in parts):
                        records.append(dict(**key,status='insufficient'));continue
                    signal=locate(parts,p,e,d)
                    z=[locate([v],p,e,d)['z']*sign for v in parts]
                    row=dict(**key,status='evaluated',original=sign*null['z'],fixed=signal['z']*sign,
                       throughput=(signal['depth']-null['depth'])/amp,k2=z[0],tess=z[1],n=signal['n'])
                    if q['blind']:
                        peaks,_=rank(r,parts)
                        last=e+round((parts[1].t[-1]-e)/p)*p
                        match=[h for h in peaks if h['sign']==sign and abs(h['period']-p)<.003*p
                            and abs(phase(e,h['period'],h['epoch']))<.65*d and
                            abs(phase(last,h['period'],h['epoch']))<.65*d]
                        row.update(matched=bool(match),max_score=max((h['z']for h in match),default=np.nan),
                                 review=any(h['review']for h in match))
                        print('Blind',r.epic,sign,radius,q['k'],row['matched'],row['review'],flush=True)
                    records.append(row)
    df=pd.DataFrame(records)
    assert df.fixed_budget.sum()==96
    emit(OUT/'injections.csv',df)


if __name__=='__main__':
    authorize(sys.argv[1])
    stage=sys.argv[2]
    if stage=='controls':calibrate(Path(sys.argv[3]))
    elif stage=='native':discovery()
    elif stage=='inject':inject()
    else:raise ValueError(stage)
