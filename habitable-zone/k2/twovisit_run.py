"""Signed C5+C18 search with an untouched campaign 16. No network and no other photometric sources."""
from collections import defaultdict
import re,sys,time,json
import numpy as np,pandas as pd
from twovisit_catalog import R,F,CONTROL,authorize,open_one,roster,channels,rows,emit,sha,stamp,keep,blob
from twovisit_profile import challenge
from twovisit_strict import gate
from compacts_run import add,energy
from deep_kernel import build,fold,scale
from deep_diagnostics import events,summary,match,proposed
from deep_run import probe,trial,eligible
AUTH=F/'authorization.json'
def calibrators(r,g,hits):
    for rec in rows(R/'clocks.csv'):
        if int(rec['epic'])!=r.epic:continue
        for sg in (1,-1):
            v=dict(period=float(rec['period']),epoch=float(rec['epoch']),duration=float(rec['duration']),sign=sg)
            yield dict(epic=r.epic,planet=rec['planet'],**v,**trial(hits,r,v),**summary(events(g,v)))
def acceptable(a,r):
    return all(b.clean is not None and len(b.clean.t)>=700 and np.ptp(b.clean.t)>max(4.,.55*r.prv) for b in a.values())
def diagnose(g,r,v,a):
    d,events0,peaks,alias=probe(g,r,v)
    h,stats=challenge(a,v)
    x=dict(**d,**h,pass_every=bool(d['screen']and h['profile_pass']))
    x['strict_triage']=gate(x)
    return x,events0,peaks,alias,stats
def inject(r,data,a):
    for j in range(3):
        p,e,d,rad,amp=proposed(data[5].t[0],r,j)
        counts={}
        for c,u in data.items():
            n,k=energy(u.t,p,e,d);counts[f'n_raw{c}']=n;counts[f'energy_raw{c}']=k
            clean=a[c].clean
            n,k=energy(clean.t,p,e,d)if clean is not None else (0,0.)
            counts[f'n_clean{c}']=n;counts[f'energy_clean{c}']=k
        for sg in (1,-1):
            v=dict(period=p,epoch=e,duration=d,sign=sg)
            row=dict(epic=r.epic,group=r.group,**v,radius=rad,depth_in=amp,**counts,usable=acceptable(a,r),
                matched=False,screen=False,profile=False,end_to_end=False,strict_triage=False)
            if not row['usable']:
                yield row;continue
            b={c:add(z,p,e,d,sg*amp)for c,z in a.items()}
            g={c:build(z.clean)for c,z in b.items()}
            hits,_=fold(g,r)
            same=[u for u in hits if u['sign']==sg and match(u,p,e,d)and eligible(u)]
            stages=[diagnose(g,r,u,b)[0]for u in same]
            fixed=summary(events(g,v))
            q,detail=challenge(b,v)
            row.update(**trial(hits,r,v),matched=bool(same),screen=any(v['screen']for v in stages),
                 profile=any(v['profile_pass']for v in stages),end_to_end=any(v['pass_every']for v in stages),
                 strict_triage=any(v['strict_triage']for v in stages),best=max((v['combined']for v in stages),default=np.nan),
                 fixed_z=fixed['z'],fixed_depth=fixed['depth'],fixed_error=fixed['error'],fixed_shape=q['profile_pass'],
                 fixed_n=q['shape_n'],fixed5=q['profile5_z'],fixed18=q['profile18_z'])
            yield row
def analyze(r):
    out=defaultdict(list);k=r.epic;ctrl=k in CONTROL
    data={c:open_one(k,c)for c in r.train}
    a={c:channels(u)for c,u in data.items()}
    use=acceptable(a,r)
    for c,u in data.items():
        out['status'].append(dict(**a[c].audit,role=r.role,group=r.group,usable=use,sigma_uncut=scale(u.t,u.f)))
    if not use:
        if ctrl:raise RuntimeError('Insufficient control inputs')
        out['injections'].extend(inject(r,data,a));return out
    g={c:build(b.clean)for c,b in a.items()}
    hits,grids=fold(g,r)
    for c,b in g.items():
        u=data[c]
        out['inventory'].append(dict(epic=k,campaign=c,group=r.group,n_fcor=u.n_fcor,n_sff=u.n_sff,simultaneous=len(u.t),
              max_dt=u.max_shift,first=b.t[0],last=b.t[-1],sigma_f=scale(b.t,b.raw.f),sigma_s=scale(b.t,b.raw.s),
              sigma=b.sig,rho=b.rho,n_reset=len(b.raw.reset),downweight=int(sum(b.w<.5))))
        out['detrending'].extend(dict(epic=k,campaign=c,**m)for m in b.par)
    out['grid']=[dict(epic=k,**v)for v in grids]
    out['ranks']=[dict(epic=k,group=r.group,**v)for v in hits]
    for v in hits:
        if not eligible(v,ctrl):continue
        info=dict(epic=k,group=r.group,sign=v['sign'],rank=v['rank'])
        diag,points,peaks,aliases,shape=diagnose(g,r,v,a)
        out['tests'].append(dict(epic=k,group=r.group,**diag))
        for key,t in [('events',points),('peaks',peaks),('residues',aliases),('profiles',shape)]:
            out[key].extend(dict(**info,**w)for w in t)
    if ctrl:
        for v in calibrators(r,g,hits):
            q,stats=challenge(a,v)
            out['controls'].append(dict(**v,**q))
    else:out['injections'].extend(inject(r,data,a))
    return out
def run(lock,commit):
    assert re.fullmatch('[0-9a-f]{40}',commit)
    start=time.monotonic();authorize(lock)
    assert json.loads((R/'seal.json').read_bytes())['registration_sha256']==lock
    if not AUTH.exists():
        keep(AUTH,blob(dict(utc=stamp(),commit=commit,registration_sha256=lock,
                access='Offline, previous 16 discovery and seven control visits only. No new observations.')))
    u=json.loads(AUTH.read_bytes());assert u['registration_sha256']==lock and u['commit']==commit
    group=roster();out=defaultdict(list)
    for i,e in enumerate(sorted(group,key=lambda k:(k not in CONTROL,k))):
        q=analyze(group[e])
        print(i+1,e,len(q['ranks']),len(q['tests']),sum(v['pass_every']for v in q['tests']),
           round(time.monotonic()-start,2),flush=True)
        for k,v in q.items():out[k].extend(v)
    assert len(out['controls'])==14 and len(out['injections'])==48 and len(out['status'])==23
    assert len({(a['epic'],a['sign'],a['radius'])for a in out['injections']})==48
    for k,v in sorted(out.items()):
        d=pd.DataFrame(v)if v else pd.DataFrame(columns=['epic'])
        emit(F/(k+('.csv.gz'if k in ('ranks','events','profiles','tests','peaks','residues','grid')else'.csv')),d)
    print('Elapsed',round(time.monotonic()-start,2),'s')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
