"""Sign-paired discovery, controls and sensitivity for the FFI cohort."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from fill_access import authorize,roster,PLAN,OUT,k2,control_pixels,known_tglc,read,emit
from fill_phot import observations,clean,groups,tglc,pixels,template,phase,width
from fill_kernel import rank,measurements,inspect,alias_grid
from imaged_kernel import locate


def response(parts,p,e,d):
    if not parts:return dict(z=0.,n=0,depth=np.nan,leave=0.)
    return locate(parts,p,e,d)


def record(answers,details,parts,p,e,d):
    a=response(parts,p,e,d)
    for sign in (1,-1):
        b=response([type(s)(**dict(vars(s),y=s.y*sign))for s in parts],p,e,d)
        assert abs(b['z']-sign*a['z'])<1.e-5
        answers.append(dict(**details,p=p,e=e,d=d,sign=sign,**b))


def controls(root):
    x,v,y,h,cp=roster()
    results=[]
    for k in read(PLAN/'known.csv').itertuples():
        data,_=k2(k.epic)
        for method,s in data.items():
            a=clean(s)
            record(results,dict(mission='K2',planet=k.source,visits=1,method=method,sector='5'),[a],k.period,k.epoch,k.duration)
    for t,g in h.groupby('tid'):
        r=next(g.itertuples())
        products=[tglc(q,j)for j,q in sorted(known_tglc(t,root).items())]
        for method in ('main','alternate'):
            parts=groups(products,method)
            record(results,dict(mission='TGLC',planet=r.planet,visits=len(parts),method=method,
                sector=' '.join(map(str,sorted(g.sector)))),parts,r.period,r.epoch,r.duration)
    for r,a,m in control_pixels(root):
        product=pixels(a,m)
        for method in ('main','alternate'):
            parts=groups([product],method)
            record(results,dict(mission='TESSCut',planet=r['planet'],visits=len(parts),method=method,
                sector=str(r['sector']),timing_error_hr=r['timing_error_hr']),parts,r['period'],r['epoch'],r['duration'])
    out=pd.DataFrame(results)
    emit(OUT/'controls.csv',out)
    print(out[(out.sign==1)&out.method.isin(('main','mix'))][['mission','planet','sector','n','z']].round(3).to_string(index=False),flush=True)


def native():
    output={k:[]for k in ('signed_index','clocks','diagnostics','grid','inventory','events','alternatives')}
    for r in roster()[0].itertuples():
        old,reset,products=observations(r)
        info=dict(epic=r.epic,tid=r.tid)
        for q in products:
            for mode in ('main','alternate'):
                z=groups([q],mode)
                out={k:v for k,v in q.items()if k not in ('time','main','alternate')}
                row=dict(**info,**out,mode=mode,usable=bool(z),binned=len(q['time']))
                if z:
                    s=z[0]
                    row.update(n=len(s.t),first=s.t[0],last=s.t[-1],sigma=s.sig,
                               hourly=s.sig*np.sqrt(s.cad*24.),rejections=s.removed)
                output['inventory'].append(row)
        for mode in old:
            s=clean(old[mode])
            row=dict(**info,mode=mode,method='K2',sector=r.train,usable=s is not None)
            if s is not None:row.update(n=len(s.t),first=s.t[0],last=s.t[-1],sigma=s.sig,cad=s.cad,
                                       hourly=s.sig*np.sqrt(s.cad*24.),rejections=s.removed)
            output['inventory'].append(row)
        views,sources=measurements(r,old,products)
        if not views:
            for sg in (1,-1):
                output['signed_index'].append(dict(**info,sign=sg,status='inadequate',retained=0,review=0,stress=0))
            continue
        hits,grid=rank(r,views['main'])
        output['grid']+=[dict(**info,**v)for v in grid]
        for sg in (1,-1):
            chosen=[h for h in hits if h['sign']==sg]
            n=0
            for i,h in enumerate(chosen):
                key=dict(**info,index=i)
                output['clocks'].append(dict(**key,**h))
                if not h['review']and h['order']>4:continue
                diag,trace,primary=inspect(h,views,sources,reset)
                output['diagnostics'].append(dict(**key,**h,**diag))
                n+=int(diag['stress_pass'])
                for q in trace:
                    if q['within_visit']or q['observable']:
                        output['events'].append(dict(**key,sign=sg,period=h['period'],epoch=h['epoch'],duration=h['duration'],**q))
                if h['order']==1 or h['review']:
                    for q in alias_grid(r,views['main'],h,primary):
                        output['alternatives'].append(dict(**key,sign=sg,seed=h['period'],**q))
            a=dict(**info,sign=sg,status='searched',retained=len(chosen),review=sum(h['review']for h in chosen),
                   stress=n,max_z=max((h['z'] for h in chosen),default=0.))
            output['signed_index'].append(a)
            print('Index',a,flush=True)
    for key,values in output.items():
        frame=pd.DataFrame(values)
        for p in ('epic','tid'):
            if p not in frame:frame[p]=[]
        emit(OUT/(key+('.csv.gz'if key in ('events','alternatives')else'.csv')),frame)


def draws(r,k2_t,products):
    rng=np.random.default_rng(int(r.epic)+9128)
    blinded=False
    for i in range(256):
        p=np.exp(rng.uniform(np.log(1.02*r.prv),np.log(min(.98*r.pem,103.))))
        e=k2_t[0]+p*rng.uniform()
        d=width(r,p)*np.sqrt(1.-rng.uniform(0.,.87)**2)
        k=int(sum(abs(phase(k2_t,p,e))<.43*d))
        t=int(sum(np.sum(abs(phase(q['time'],p,e))<.43*d)for q in products))
        visible=k>=3 and t>=6
        blind=visible and not blinded
        blinded|=blind
        yield dict(draw=i,p=p,e=e,d=d,n_k=k,n_t=t,budget=i<12,visible=visible,blind=blind)
        if i>=11 and blinded:break


def injections():
    records=[]
    for r in roster()[0].itertuples():
        old,_,products=observations(r)
        left=clean(old['mix'])
        right=groups(products)
        if left is None or not right:
            records.append(dict(epic=r.epic,tid=r.tid,status='unusable'))
            continue
        for u in draws(r,left.t,products):
            p=u['p'];e=u['e'];d=u['d']
            orig=response([left,*right],p,e,d)
            for rad in (1.6,2.5):
                for sg in (1,-1):
                    depth=sg*(rad/(109.076*r.r))**2*1.e6/(1.+r.blend)
                    v=(p,e,d,depth)
                    row=dict(epic=r.epic,tid=r.tid,radius=rad,sign=sg,amp=depth,**u)
                    a=clean(old['mix'],v)
                    b=groups(products,'main',v)
                    if a is None or not b:
                        records.append(dict(**row,status='insufficient'));continue
                    y=response([a,*b],p,e,d)
                    row.update(status='evaluated',n=y['n'],base=sg*orig['z'],fixed=sg*y['z'],k2=sg*response([a],p,e,d)['z'],
                        tess=sg*response(b,p,e,d)['z'],throughput=(y['depth']-orig['depth'])/depth)
                    if u['blind']:
                        views,_=measurements(r,old,products,inj=v,full=False)
                        hits,_=rank(r,views['main'])
                        last=e+round((b[-1].t[-1]-e)/p)*p
                        pairs=[h for h in hits if h['sign']==sg and abs(h['period']/p-1.)<.003 and
                            max(abs(phase(e,h['period'],h['epoch'])),abs(phase(last,h['period'],h['epoch'])))<.65*d]
                        row.update(matched=bool(pairs),review=any(h['review']for h in pairs),
                            recovered=max((h['z']for h in pairs),default=0.))
                        print('blind',r.epic,rad,sg,u['draw'],row['matched'],row['review'],flush=True)
                    records.append(row)
    emit(OUT/'injections.csv',pd.DataFrame(records))


if __name__=='__main__':
    authorize(sys.argv[1])
    task=sys.argv[2]
    if task=='controls':controls(Path(sys.argv[3]))
    elif task=='native':native()
    elif task=='inject':injections()
    else:raise ValueError(task)
