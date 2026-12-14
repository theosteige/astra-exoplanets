"""Cross-star correction of signed C5+C18 scores with leave-one-target-out controls."""
import sys
import numpy as np
import pandas as pd
from peer_access import OUT,PLAN,authorize,info,read,emit,observations
from peer_kernel import WIDTHS,MODES,process,reference,corrected,hits,prune,nearest,calendar,event_indices,fixed
from imaged_kernel import CAD,phase
from drift_plan import CAL


def diagnostics(h,z):
    d=h['duration'];sg=h['sign'];p=h['period'];e=h['epoch']
    records=[]
    for c in (5,18):
        _,vals,stats,raw,adjusted,conflict=z[c,d]
        for j,t,i in event_indices(c,p,e,h['cycles']):
            a,b=vals[i]
            row=dict(camp=c,sign=sg,p=p,t=e,d=d,cycle=j,tc=t,usable=b>0.,score=a*sg,
                     depth=a*sg/b if b>0. else np.nan,weight=b,disagreement=conflict[i])
            for m in MODES:
                n,mu,f,tail=[v[i] for v in stats[m]]
                row.update({m+'_peers':int(n),m+'_mean':mu*sg,m+'_inflation':f,m+'_tail':tail,
                            m+'_original':sg*raw[m][i,0],m+'_z':sg*adjusted[m][0][i],m+'_w':adjusted[m][1][i]})
            records.append(row)
    q=pd.DataFrame(records)
    s=q[q.usable]
    # C++ evaluates the C18 epoch relative to the integer separation. Verify
    # reconstructed profiles at machine precision for every retained maximum.
    assert len(s)==h['n'] and abs(s.score@s.weight/np.linalg.norm(s.weight)-h['z'])<1.e-6,(h,s[['camp','tc','score','weight']].to_dict())
    summary={}
    for m in MODES:
        for label,sub in [('joint',s),('5',s[s.camp==5]),('18',s[s.camp==18])]:
            v=sub[m+'_z'];w=sub[m+'_w']
            summary[m+'_'+label]=v@w/np.linalg.norm(w)
    both=(s.main_inflation<=1.7)&(s.pdc_inflation<=1.7)&(s.disagreement<=2.5)
    g=s[both]
    stable=g.score@g.weight/np.linalg.norm(g.weight)if len(g)else 0.
    good=(h['review']and min(summary['pdc_joint'],summary['main_joint'])>=4.7 and
          min(summary[m+'_'+str(c)]for c in (5,18)for m in MODES)>=1.35 and
          g.camp.nunique()==2 and stable>=5.65 and h['radius']<=2.6)
    lo,hi=CAL[16]
    forecast=[e+k*p for k in range(int(np.ceil((lo-e)/p)),1+int(np.floor((hi-e)/p)))]
    summary.update(stable=stable,stress_pass=bool(good),n_stable=int(both.sum()),
      observed=' '.join(f'{t:.6f}'for t in s.tc),scores=' '.join(f'{v:.2f}'for v in s.score),
      n_nominal=len(forecast),geometric_only=' '.join(f'{t:.6f}'for t in forecast))
    return summary,records


def positive(r,ref,own,masks):
    data=process(observations(r),True)
    rows=[]
    for a in masks[(masks.epic==r.epic)&(masks.role=='catalog')&(masks.default==1)].itertuples():
        w=nearest(a.duration)
        parts={}
        for c in map(int,r.campaigns.split()):
            _,g,*_=next(corrected(c,w,own,ref,{'control':data}))
            parts[c]=g
        for sign in (1,-1):
            q=fixed(parts,a.period,a.epoch,sign)
            rows.append(dict(epic=r.epic,tid=r.tid,planet=a.source,sign=sign,p=a.period,e=a.epoch,
                             duration=a.duration,width=w,**q))
    return rows


def injection(r,obs,pairs):
    if not all(a.status=='evaluated'for a in pairs.values()):return {}
    out={}
    for sg,a in pairs.items():
        assert sg==np.sign(a.depth)
        out[sg]=process(obs,False,(a.p,a.e,a.d,a.depth))
    return out


def candidate(r,own,ref,pairs,groups,include):
    key=dict(epic=r.epic,tid=r.tid,role=r.role)
    usable=all(v is not None for v in own.values())
    groups['inventory']+=[dict(**key,camp=c,mode=m,n=0 if v is None else len(v.t),
                              sigma=np.nan if v is None else v.sig)for (c,m),v in own.items()]
    tests={0:own}
    if include and usable:tests.update(injection(r,observations(r),pairs))
    saved={};matches={lab:[]for lab in tests};fixed_clock={}
    if usable:
        for d in WIDTHS:
            profiles={lab:{}for lab in tests}
            for c in (5,18):
                for result in corrected(c,d,own,ref,tests):
                    label,g,stats,_,_,_=result
                    if label==0:saved[c,d]=result
                    profiles[label][c]=g
            for label,parts in profiles.items():
                h,counters=hits(r,d,parts)
                matches[label]+=h
                if not label and counters:
                    cells={f'n{c}':int((g[:,1]>0.).sum())for c,g in parts.items()}
                    groups['grid'].append(dict(**key,**counters,**cells))
                if include and len(tests)>1:
                    a=pairs[1]
                    if nearest(a.d)==d:fixed_clock[label]=fixed(parts,a.p,a.e,label or 1)
    survivors=prune(matches[0])
    for sg in (1,-1):
        trial=[h for h in survivors if h['sign']==sg]
        detailed=[]
        for h in trial:
            groups['clock'].append(dict(**key,**h))
            if h['review']or h['order']<=3:
                summary,records=diagnostics(h,saved)
                groups['diagnostics'].append(dict(**key,**h,**summary))
                groups['events']+=[dict(**key,**v)for v in records]
                detailed.append(summary)
        groups['signed_index'].append(dict(**key,sign=sg,status='searched'if usable else 'inadequate',
           retained=len(trial),review=sum(h['review']for h in trial),stress=sum(z['stress_pass']for z in detailed)))
        if not include:continue
        a=pairs[sg]
        initial=dict(**key,sign=sg,radius=a.radius,period=a.p,t=a.e,d=a.d,
            status='evaluated' if sg in fixed_clock else 'unavailable',matched=False,review=False)
        if sg in fixed_clock:
            v=fixed_clock[sg];w=fixed_clock[0]
            last=a.e+round((own[18,'main'].t[-1]-a.e)/a.p)*a.p
            m=[h for h in prune(matches[sg])if h['sign']==sg and abs(h['period']-a.p)<.003*a.p
               and abs(phase(a.e,h['period'],h['epoch']))<.65*a.d and abs(phase(last,h['period'],h['epoch']))<.65*a.d]
            initial.update(**v,before=w['z']*sg,width=nearest(a.d),matched=bool(m),
               review=any(h['review']for h in m),throughput=(v['depth']-sg*w['depth'])/abs(a.depth),
               max_z=max((h['z']for h in m),default=np.nan))
        groups['injections'].append(initial)
    print(r.epic,'Counts',[(a['sign'],a['retained'],a['review'],a['stress'])for a in groups['signed_index'][-2:]],flush=True)


def run(digest,include=True):
    authorize(digest)
    x,ctl,_,windows=info()
    injection_cases={(a.epic,a.sign):a for a in read(PLAN/'injections.csv').itertuples()}
    targets=[r if np.isfinite(r.blend)else r._replace(blend=.05)for r in x.itertuples()]
    base={r.epic:process(observations(r))for r in targets}
    ref=reference(base)
    print('Reference built from previous discovery receipts only',flush=True)
    controls=[]
    for r in list(ctl.itertuples())+[v for v in targets if v.role=='known_inner']:
        controls+=positive(r,ref,base.get(r.epic,{}),windows)
    assert len(controls)==18
    emit(OUT/'controls.csv',pd.DataFrame(controls))
    print('Control responses',[(s['planet'],round(s['z'],2))for s in controls if s['sign']==1],flush=True)
    groups={key:[]for key in ('inventory','signed_index','grid','clock','diagnostics','events','injections')}
    for r in targets:
        pairs={sg:injection_cases[r.epic,sg]for sg in (1,-1)}
        candidate(r,base[r.epic],ref,pairs,groups,include)
    assert len(groups['signed_index'])==146 and (not include or len(groups['injections'])==146)
    for name,records in groups.items():
        if not records:continue
        df=pd.DataFrame(records)
        if name=='signed_index':print(df.groupby(['status','sign'])[['retained','review','stress']].sum())
        if name=='injections':print(df.groupby(['status','sign'])[['matched','review']].sum())
        suffix='.csv.gz'if name in ('clock','diagnostics','events')else '.csv'
        emit(OUT/(name+suffix),df)


if __name__=='__main__':run(sys.argv[1])
