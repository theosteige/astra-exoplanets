"""Run only from the exact signed local discovery inventory. No network."""
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace as NS
import csv,json,sys,time,hashlib
import numpy as np,pandas as pd
from deep_catalog import authorize,open_one,roster,F,R,sha
from deep_diagnostics import match,proposed,screening,annotate,events,summary
from deep_kernel import build,fold,template,CAD,scale
from block19_catalog import emit
from nearby_catalog import pin

def probe(folds,r,v):
    diagnosis,events0,periodograms,alias=annotate(folds,v)
    return {**v,**diagnosis,**screening(r,v,diagnosis)},events0,periodograms,alias

def trial(records,r,reference):
    p,e,d=reference['period'],reference['epoch'],reference['duration']
    out={}
    for sg,key in [(1,'dip'),(-1,'rise')]:
        g=[v for v in records if v['sign']==sg and match(v,p,e,d)]
        out[key+'_rank']=min((v['rank']for v in g),default=0)
        out[key+'_value']=max((v['rating']for v in g),default=0.)
    return out

def catalog(r,folds,records):
    clocks=pd.read_csv('findings/singlefold/controls.csv')
    for v in clocks[clocks.epic.eq(r.epic)].itertuples():
        ref=dict(period=v.period,epoch=v.epoch,duration=v.duration,sign=1)
        dep=summary(events(folds,ref))
        yield dict(epic=r.epic,planet=v.name,**ref,**trial(records,r,ref),**dep)

def eligible(v,ctrl=False):
    return v['rank']<=6 and v['rating']>=4.05 and v['z']>=4.5 and (ctrl or .19<v['radius']<3.6)

def inject(data,r,i):
    p,e,d,rad,amplitude=proposed(data[r.train[0]].t[0],r,i)
    info=[];h={}
    for c,s in data.items():
        u=template(s.t,p,e,d,CAD);h[c]=u
        ids=np.rint((s.t-e)/p).astype(int)
        info.extend(np.sum(u[ids==j]**2)for j in sorted(set(ids[u>.02])))
    for sg in (1,-1):
        a={}
        for c,s in data.items():
            f=s.f-sg*h[c]*amplitude;b=s.s-.89*sg*h[c]*amplitude
            a[c]=build(NS(**{**vars(s),'f':f,'s':b}))
        r0,g=fold(a,r)
        ref=dict(period=p,epoch=e,duration=d,sign=sg)
        match1=trial(r0,r,ref)
        nominated=[q for q in r0 if q['sign']==sg and match(q,p,e,d)and eligible(q)]
        scored=[probe(a,r,q)[0]for q in nominated]
        observed=summary(events(a,ref))
        best=max((k['combined']for k in scored),default=np.nan)
        q=any(k['screen']for k in scored)
        yield dict(epic=r.epic,**ref,injected_radius=rad,applied_depth=amplitude,
            available=sum(1 for t in info if t>.42),energy=sum(info),match_top6=bool(nominated),end_to_end=q,
            match_best=best,**match1,**observed)

def process(r,allocation):
    data={c:open_one(r.epic,c)for c in r.train}
    t={c:build(x)for c,x in data.items()}
    records,grids=fold(t,r)
    out=defaultdict(list);k=r.epic
    for c,b in t.items():
        a=b.raw
        out['inventory'].append(dict(epic=k,campaign=c,group=r.group,n_fcor=a.n_fcor,n_sff=a.n_sff,
          simultaneous=len(a.t),max_dt=a.max_shift,first=a.t[0],last=a.t[-1],
          sigma_f=scale(a.t,a.f),sigma_s=scale(a.t,a.s),sigma=b.sig,rho=b.rho,
          n_reset=len(a.reset),downweight=int(sum(b.w<.5))))
        out['detrending'].extend(dict(epic=k,campaign=c,**m)for m in b.par)
    out['grid']=[dict(epic=k,**m)for m in grids]
    out['ranks']=[dict(epic=k,group=r.group,**v)for v in records]
    ctrl=r.role=='positive_control'
    for v in records:
        if not eligible(v,ctrl):continue
        j=dict(epic=k,group=r.group,sign=v['sign'],rank=v['rank'])
        diag,points,peaks,aliases=probe(t,r,v)
        out['tests'].append(dict(epic=k,group=r.group,**diag))
        out['events'].extend(dict(**j,**b)for b in points)
        out['peaks'].extend(dict(**j,**b)for b in peaks)
        out['residues'].extend(dict(**j,**b)for b in aliases)
    if ctrl:out['controls'].extend(catalog(r,t,records))
    else:out['injections'].extend(inject(data,r,allocation[k]))
    return out

def run(lock):
    t0=time.monotonic();authorize(lock)
    group=roster()
    # Hash order blocks accidental sensitivity sorting by star brightness.
    a=sorted((e for e,z in group.items()if z.role=='discovery'),key=lambda e:sha(str(e).encode()))
    allocation={e:i for i,e in enumerate(a)}
    out=defaultdict(list)
    for i,e in enumerate(sorted(group,key=lambda k:(group[k].role!='positive_control',k))):
        ans=process(group[e],allocation)
        for key,records in ans.items():out[key].extend(records)
        print(i+1,e,len(ans['ranks']),len(ans['tests']),sum(v['screen']for v in ans['tests']),round(time.monotonic()-t0,2),flush=True)
    assert len(out['controls'])==4 and len(out['inventory'])==144 and len(out['injections'])==218
    for k,v in sorted(out.items()):
        frame=pd.DataFrame(v)
        if frame.empty:frame=pd.DataFrame(columns=['epic'])
        emit(F/(k+('.csv.gz'if k in ('ranks','events','tests','peaks','residues','grid')else'.csv')),frame)
    print('Elapsed',round(time.monotonic()-t0,1),'s')
if __name__=='__main__':run(sys.argv[1])
