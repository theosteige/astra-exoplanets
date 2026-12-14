"""Signed discovery pass. No fallback to any observation outside the verified split."""
from types import SimpleNamespace as NS
from collections import defaultdict
import time,sys,json
import numpy as np,pandas as pd
from spectators_catalog import authorize,open_one,roster,F,R,sha,emit,CONTROL
from spectators_status import channels,AUTH,verify_one,S
from interlock_score import score_fixed
from interlock_shape import finite,integrate
from spectators_earlier import annotate
from deep_run import catalog,trial
from deep_diagnostics import match,proposed,events,summary
from deep_kernel import build,fold,template,CAD,scale
from compacts_profile import challenge
from compacts_run import add,energy,suitable
from spectators_history import keep,blob

def eligible(v,ctrl=False):
    return v['rank']<=8 and v['rating']>=4.00 and v['z']>=4.45 and (ctrl or .19<v['radius']<3.6)
def signed(a,r,streams,v):
    s,points,peaks,aliases,profiles=score_fixed(a,r,streams,v)
    d,m,e=finite(a,r,streams,v)
    return {**s,**d},points,peaks,aliases,profiles,m,e
def inject(r,u,a):
    c=u.c
    for j in range(3):
        p,e,d,rad,amp=proposed(u.t[0],r,j)
        nt,et=energy(u.t,p,e,d)
        n,k=energy(a.clean.t,p,e,d)if a.clean is not None else (0,0.)
        for sg in (1,-1):
            ref=dict(period=p,epoch=e,duration=d,sign=sg)
            row=dict(epic=r.epic,**ref,radius=rad,depth_in=amp,n_raw=nt,energy_raw=et,n_clean=n,energy_clean=k,
                     usable=suitable(a,r),matched=False,screen=False,profile=False,legacy_pass=False,robust=False,end_to_end=False)
            if not row['usable']:
                yield row;continue
            b=add(a,p,e,d,sg*amp);o={c:build(b.clean)}
            records,grids=fold(o,r)
            same=[q for q in records if q['sign']==sg and match(q,p,e,d)and eligible(q)]
            stages=[signed(b,r,o,q)[0]for q in same]
            fixed=summary(events(o,ref))
            row.update(**trial(records,r,ref),matched=bool(same),screen=any(v['screen']for v in stages),
                profile=any(v['profile_pass']for v in stages),legacy_pass=any(v['legacy_pass']for v in stages),
                robust=any(v['robust']for v in stages),end_to_end=any(v['finite_pass']for v in stages),
                local_trials=sum(v['n_local']for v in stages),phases_or_pairs=sum(g['phases_or_pairs']for g in grids),
                best=max([v['combined']for v in stages],default=np.nan),fixed_z=fixed['z'],fixed_depth=fixed['depth'],fixed_error=fixed['error'])
            yield row
def analyze(r):
    c,=r.train;k=r.epic
    out=defaultdict(list);ctrl=r.role=='positive_control'
    if (S/'failures'/f'{k}_{c}.json').exists():
        assert not ctrl and not (S/f'{k}_{c}.json').exists()
        out['status'].append(dict(epic=k,campaign=c,role=r.role,usable=False,missing_status=True))
        for radius in (1.,1.6,2.5):
            for sign in (1,-1):
                out['injections'].append(dict(epic=k,sign=sign,radius=radius,usable=False,matched=False,screen=False,profile=False,
                  legacy_pass=False,robust=False,end_to_end=False))
        return out
    u=open_one(k,c);b=channels(u)
    use=suitable(b,r)
    out['status'].append(dict(**b.audit,role=r.role,usable=use,sigma_uncut=scale(u.t,u.f),missing_status=False))
    if not use:
        if ctrl:raise RuntimeError('Insufficient control inputs')
        out['injections'].extend(inject(r,u,b));return out
    a=build(b.clean);streams={c:a};records,grids=fold(streams,r)
    out['inventory'].append(dict(epic=k,campaign=c,group=r.group,n_fcor=u.n_fcor,n_sff=u.n_sff,
               simultaneous=len(u.t),max_dt=u.max_shift,first=a.t[0],last=a.t[-1],sigma_f=scale(a.t,a.raw.f),
               sigma_s=scale(a.t,a.raw.s),sigma=a.sig,rho=a.rho,n_reset=len(a.raw.reset),downweight=int(sum(a.w<.5))))
    out['detrending'].extend(dict(epic=k,campaign=c,**m)for m in a.par)
    out['grid']=[dict(epic=k,**v)for v in grids]
    out['ranks']=[dict(epic=k,group=r.group,selected=eligible(v,ctrl),**v)for v in records]
    for v in records:
        if not eligible(v,ctrl):continue
        info=dict(epic=k,group=r.group,sign=v['sign'],rank=v['rank'])
        diag,points,peaks,aliases,shape,second,shape2=signed(b,r,streams,v)
        out['tests'].append(dict(epic=k,group=r.group,**diag))
        if second is not None:out['reprofile'].append(dict(epic=k,group=r.group,**second))
        for key,probe_rows in [('events',points),('peaks',peaks),('residues',aliases),('profiles',shape),('refit_profiles',shape2)]:
            out[key].extend(dict(**info,**w)for w in probe_rows)
    if ctrl:
        for row in catalog(r,streams,records):
            for sign in (1,-1):
                v={**row,'sign':sign}
                q,detail=challenge(b,v)
                q1,center=integrate(b,r,v)
                out['controls'].append(dict(**v,**q,**q1))
    else:out['injections'].extend(inject(r,u,b))
    return out
def run(lock):
    start=time.monotonic()
    assert AUTH.is_file()and json.loads(AUTH.read_bytes())['registration_sha256']==lock
    authorize(lock)
    group=roster()
    for e,r in group.items():
        if e in CONTROL:continue
        c=r.train[0]
        failed=S/'failures'/f'{e}_{c}.json'
        if failed.is_file():
            assert len(json.loads(failed.read_bytes()))==4 and not (S/f'{e}_{c}.json').exists()
        else:verify_one(e,c)
    out=defaultdict(list)
    for i,e in enumerate(sorted(group,key=lambda k:(k not in CONTROL,k))):
        q=analyze(group[e])
        print(i+1,e,len(q['ranks']),len(q['tests']),sum(v['finite_pass']for v in q['tests']),round(time.monotonic()-start,2),flush=True)
        for k,v in q.items():out[k].extend(v)
    n=len(group)-len(CONTROL)
    assert len(out['controls'])==8 and len(out['injections'])==6*n and len(out['status'])==len(group)
    assert len({(a['epic'],a['sign'],a['radius'])for a in out['injections']})==6*n
    for k,v in sorted(out.items()):
        d=pd.DataFrame(v)if v else pd.DataFrame(columns=['epic'])
        emit(F/(k+('.csv.gz'if k in ('ranks','events','profiles','tests','peaks','residues','grid','reprofile','refit_profiles')else'.csv')),d)
    # Prior discovery overlap is descriptive. The entire search is written
    # before the original discovery periods or epochs are read here.
    annotate()
    print('Previously used discovery visits only. Elapsed',round(time.monotonic()-start,2),'s')
if __name__=='__main__':run(sys.argv[1])
