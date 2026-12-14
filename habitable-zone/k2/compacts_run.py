"""Locked signed K2 discovery reanalysis on 22 primaries and 3 known control systems."""
from types import SimpleNamespace as NS
from collections import defaultdict
import time,sys,json
import numpy as np,pandas as pd
from compacts_catalog import authorize,open_one,roster,F,R,sha,emit,CONTROL
from compacts_status import channels,AUTH,verify_one
from compacts_profile import challenge
from deep_run import catalog,probe,eligible,trial
from deep_diagnostics import match,proposed,events,summary
from deep_kernel import build,fold,template,CAD,scale
from compacts_history import keep,blob

def add(a,p,e,d,delta):
    def shifted(u):
        if u is None:return None
        m=delta*template(u.t,p,e,d,CAD)
        return NS(**{**vars(u),'f':u.f-m,'s':u.s-.89*m})
    return NS(basic=shifted(a.basic),strict=shifted(a.strict),clean=shifted(a.clean),marked=a.marked,audit=a.audit)

def accepted(t,r,v,a):
    diag,points,peaks,alias=probe(t,r,v)
    h,stats=challenge(a,v)
    return dict(**diag,**h,pass_every=bool(diag['screen']and h['profile_pass'])),points,peaks,alias,stats

def energy(t,p,e,d):
    h=template(t,p,e,d,CAD)
    c=np.rint((t-e)/p).astype(int)
    w=[float(np.sum(h[c==i]**2))for i in set(c[h>.02])]
    return int(sum(v>.42 for v in w)),float(sum(w))

def suitable(a,r):
    return a.clean is not None and len(a.clean.t)>=700 and np.ptp(a.clean.t)>max(4.,1.95*r.prv)

def inject(r,u,a):
    c=u.c
    for j in range(3):
        p,e,d,rad,amp=proposed(u.t[0],r,j)
        nt,et=energy(u.t,p,e,d)
        n,k=energy(a.clean.t,p,e,d)if a.clean is not None else (0,0.)
        for sg in (1,-1):
            ref=dict(period=p,epoch=e,duration=d,sign=sg)
            row=dict(epic=r.epic,**ref,radius=rad,depth_in=amp,n_raw=nt,energy_raw=et,n_clean=n,energy_clean=k,
                     usable=suitable(a,r),matched=False,screen=False,profile=False,end_to_end=False)
            if not row['usable']:
                yield row;continue
            b=add(a,p,e,d,sg*amp);o={c:build(b.clean)}
            records,_=fold(o,r)
            same=[q for q in records if q['sign']==sg and match(q,p,e,d)and eligible(q)]
            stages=[accepted(o,r,q,b)[0]for q in same]
            fixed=summary(events(o,ref))
            row.update(**trial(records,r,ref),matched=bool(same),screen=any(v['screen']for v in stages),
                profile=any(v['profile_pass']for v in stages),end_to_end=any(v['pass_every']for v in stages),
                best=max([v['combined']for v in stages],default=np.nan),fixed_z=fixed['z'],fixed_depth=fixed['depth'],fixed_error=fixed['error'])
            yield row

def analyze(r):
    c,=r.train;k=r.epic
    u=open_one(k,c);b=channels(u)
    out=defaultdict(list);ctrl=r.role=='positive_control'
    use=suitable(b,r)
    out['status'].append(dict(**b.audit,role=r.role,usable=use,sigma_uncut=scale(u.t,u.f)))
    if not use:
        if ctrl:raise RuntimeError('Insufficient control inputs')
        out['injections'].extend(inject(r,u,b));return out
    a=build(b.clean);streams={c:a};records,grids=fold(streams,r)
    out['inventory'].append(dict(epic=k,campaign=c,group=r.group,n_fcor=u.n_fcor,n_sff=u.n_sff,
               simultaneous=len(u.t),max_dt=u.max_shift,first=a.t[0],last=a.t[-1],sigma_f=scale(a.t,a.raw.f),
               sigma_s=scale(a.t,a.raw.s),sigma=a.sig,rho=a.rho,n_reset=len(a.raw.reset),downweight=int(sum(a.w<.5))))
    out['detrending'].extend(dict(epic=k,campaign=c,**m)for m in a.par)
    out['grid']=[dict(epic=k,**v)for v in grids]
    out['ranks']=[dict(epic=k,group=r.group,**v)for v in records]
    for v in records:
        if not eligible(v,ctrl):continue
        info=dict(epic=k,group=r.group,sign=v['sign'],rank=v['rank'])
        diag,points,peaks,aliases,shape=accepted(streams,r,v,b)
        out['tests'].append(dict(epic=k,group=r.group,**diag))
        for key,probe_rows in [('events',points),('peaks',peaks),('residues',aliases),('profiles',shape)]:
            out[key].extend(dict(**info,**w)for w in probe_rows)
    if ctrl:
        for row in catalog(r,streams,records):
            for sign in (1,-1):
                v={**row,'sign':sign}
                q,detail=challenge(b,v)
                out['controls'].append(dict(**v,**q))
    else:out['injections'].extend(inject(r,u,b))
    return out

def run(lock):
    start=time.monotonic()
    assert AUTH.is_file()and json.loads(AUTH.read_bytes())['registration_sha256']==lock
    authorize(lock)
    group=roster()
    for e,r in group.items():
        if e not in CONTROL:verify_one(e,r.train[0])
    out=defaultdict(list)
    for i,e in enumerate(sorted(group,key=lambda k:(k not in CONTROL,k))):
        q=analyze(group[e]);print(i+1,e,len(q['ranks']),len(q['tests']),sum(v['pass_every']for v in q['tests']),round(time.monotonic()-start,2),flush=True)
        for k,v in q.items():out[k].extend(v)
    assert len(out['controls'])==8 and len(out['injections'])==132 and len(out['status'])==25
    assert len({(a['epic'],a['sign'],a['radius'])for a in out['injections']})==132
    for k,v in sorted(out.items()):
        d=pd.DataFrame(v)if v else pd.DataFrame(columns=['epic'])
        emit(F/(k+('.csv.gz'if k in ('ranks','events','profiles','tests','peaks','residues','grid')else'.csv')),d)
    print('Spent D only. Elapsed',round(time.monotonic()-start,2),'s')
if __name__=='__main__':run(sys.argv[1])
