"""Recheck only the same two C5 discovery series. The return is calendar geometry only."""
import csv,json,gzip,hashlib,shutil,sys
from pathlib import Path
from collections import defaultdict
from types import SimpleNamespace as NS
import numpy as np, pandas as pd
from scipy.special import logsumexp
from scipy.stats import binom,norm
from astropy.timeseries import LombScargle
from interlock_catalog import authorize,roster,open_one
from interlock_status import channels,verify_one
from interlock_shape import RAT,OFFSET,DRATE,LOGW,windows,duration0,DURATION
from anchored_model import trapezoid,projection,bf,centers,match
from deep_kernel import build,phase,CAD,mad
from interlock_context import calendar
from block19_catalog import emit

EPICS=(211604848,211636079)
S=Path('findings/clock_stress')
F=Path('findings/interlock')
PLAN='8edfb76a73e3b49855e82e43a4f56ad464051d5565c3114889c311005a3dfe6b'
LOCK='31a41ec91b3e07daace8df45ba876a3451d2eb7df4cc8d241f898b62ef6bf10e'
HASH=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
RECS=defaultdict(list)
def audit():
    assert __debug__ and HASH(S/'plan.sha256')==PLAN
    for line in (S/'plan.sha256').read_text().splitlines():
        h,p=line.split()
        assert HASH(p)==h,p
    for p,h in json.loads((F/'sha256.json').read_bytes()).items():
        assert HASH(p)==h,p
def put(name,k,**fields):
    RECS[name].append({**k,**fields})
def summary(A,B):
    return dict(A=A,B=B,z=B/np.sqrt(A),depth=B/A,error=1./np.sqrt(A)) if A>1.e-15 else dict(A=0.,B=0.,z=np.nan,depth=np.nan,error=np.nan)
def local(s,tc,d,sg,wing,deg=2,omit=(),mu=0.):
    idx=np.where(abs(s.t-tc)<wing)[0]
    if len(omit):idx=idx[~np.isin(idx,omit)]
    x=s.t[idx]-tc
    h=trapezoid(x,d); use=h>.025
    cov=h.sum()*CAD/(d*.865)
    n=int(use.sum());m=len(x)
    flank=min(sum(x<-.5*(d+CAD)),sum(x>.5*(d+CAD)))
    y=-sg*s.y[idx]-mu
    if m>=12 and flank>=3 and n>0:
        q=projection(x,s.sig,max(0.,s.rho),degree=deg)
        a,b=(q@h)@h,(q@h)@y
        infl=(q@h)*y
        ids=idx[use][np.argsort(-infl[use])]
    else:a=b=0.;ids=np.array([],int)
    return NS(tc=tc,coverage=cov,exposures=n,n=m,flank=flank,covered=bool(cov>=.63 and n>=2 and a>1.e-15),
              ids=ids,**summary(a,b))
def stack(xs,allrows=False):
    z=[v for v in xs if allrows or v.covered]
    return dict(n=sum(v.covered for v in z),**summary(sum(v.A for v in z),sum(v.B for v in z)))
def grid(s,d,sg,p,e,wing,**kwargs):
    return [local(s,tc,d,sg,wing,**kwargs)for j,tc in centers(s.t,p,e)]
def calendar_count(p,e,d,margin=1.):
    a,b=calendar()[18]
    j0=np.ceil((a+margin+.5*d-e)/p)
    j1=np.floor((b-margin-.5*d-e)/p)
    return j0,j1,np.maximum(0,j1-j0+1).astype(int)
def geometry(k,q,r,kind):
    p,e,d=q.period,q.epoch,q.duration
    j0,j1,n=calendar_count(p,e,d)
    w=np.arange(j0,j1+1)
    t=e+p*w
    put('geometry',k,model=kind,period=p,epoch=e,duration=d,optimistic=r.prv<=p<=r.pem,conservative=r.prg<=p<=r.pmg,
        n_count=n,nominal=calendar_count(p,e,d,0.)[2],cycles=' '.join(str(int(j))for j in w),
        bkjd=' '.join('%.8f'%x for x in t))
def protection(a,r,v):
    d0=duration0(r,v)
    return abs(phase(a.clean.t,v['period'],v['epoch']))>1.61*d0+CAD
def contexts(key,q,v,a,r,tm,qm,events):
    d0=duration0(r,v);wing=max(.275,d0*3.95)
    use=protection(a,r,v)
    p,e,d,sg=q.period,q.epoch,q.duration,q.sign
    cases={name:build(a.clean,mode=name,protect=use)for name in ('full','fc','ss','plain')}
    s=cases['full'];t=s.t
    C=list(centers(t,p,e))
    raw=grid(s,d,sg,p,e,wing)
    near=abs(match(t,a.clean.reset)[1])
    for i,(j,tc)in enumerate(C):
        item=raw[i]
        tmap=abs(tm-tc)<.5*(d+CAD)
        keep=abs(t-tc)<.5*(d+CAD)
        bad=qm[tmap]
        u=events[events.cycle==j]
        prev={field:u[field].iloc[0]if len(u)else np.nan for field in ('same','opposite','same_channel','coincident','gap_flag')}
        dropped=stack(raw[:i]+raw[i+1:])
        per=local(s,tc,d,sg,wing,omit=item.ids[:1])
        field=dict(**key,cycle=j)
        put('event_check',field,**{g:f for g,f in vars(item).items()if g!='ids'},mission=len(bad),nonzero=int(sum(bad!=0)),
            mission_flags=' '.join(map(str,bad)),n_pair=sum(keep),nearest_pair_d=min(abs(t-tc)),reset_cadences=min(abs(a.clean.reset-tc),default=np.inf)/CAD,
            z_after_deleting_best=per.z,n_without_event=dropped['n'],z_without_event=dropped['z'],**prev)
        shifted=[]
        for step in np.r_[-120:-11,12:121]:
            m=local(s,tc+step*CAD,d,sg,wing)
            if m.covered and abs(m.coverage-item.coverage)<.1:shifted.append(m.z)
        el=np.asarray(shifted)
        put('shifts',field,n=len(el),center_z=item.z,greater=int(sum(el>=item.z)),less=int(sum(el<=-item.z)),
            robust_scale=mad(el)if len(el)>10 else np.nan,max_z=max(el,default=np.nan),min_z=min(el,default=np.nan))
        if keep.any():
            for x in np.flatnonzero(keep):
                put('samples',field,bkjd=t[x],dt_cad=(t[x]-tc)/CAD,frac=trapezoid(t[x]-tc,d),
                    fcor=cases['fc'].y[x],sff=cases['ss'].y[x],combined=s.y[x],reset_delay=near[x]/CAD)
    def rebuild(label,st,drop=(),degree=2,offset=0.):
        grid0=grid(st,d,sg,p,e+offset,wing,omit=drop,deg=degree)
        spread=stack(grid0,True)
        put('variants',key,variant=label,removed=len(drop),rho=st.rho,sigma=st.sig,
            **stack(grid0),z_partial=spread['z'],depth_partial=spread['depth'])
        return spread['z']
    for name,st in cases.items():rebuild(name,st)
    rebuild('linear',s,degree=1);rebuild('cubic',s,degree=3)
    rebuild('half_phase',s,offset=p*.5)
    rebuild('abs4',s,np.flatnonzero(abs(s.y)>4.*s.sig))
    for b in (1,2):rebuild('reset'+str(b),s,np.flatnonzero(near<b*CAD))
    clip=[u.ids[0]for u in raw if u.covered and len(u.ids)]
    rebuild('each_best',s,clip)
    # Find the one and two in-window removals giving the smallest partial stack.
    ids=[int(j)for u in raw if u.covered for j in u.ids]
    from itertools import combinations
    for n in (1,2):
        def evaldrop(omit):
            rows=[local(s,u.tc,d,sg,wing,omit=omit)if np.isin(omit,u.ids).any()else u for u in raw]
            return stack(rows,True)['z']
        drop=min(combinations(ids,n),key=evaldrop)
        rebuild('worst_remove'+str(n),s,drop)
        put('worst_deletions',key,n=n,indices=' '.join(map(str,drop)),times=' '.join('%.8f'%t[j]for j in drop),z=evaldrop(drop))
    # Different P divisions must put every expected extra D event back into the stack.
    for factor in (1,2,3,4,5,6,-2,-3):
        for m in range(-factor if factor<0 else 1):
            pp=p/factor if factor>0 else p*(-factor)
            ee=e+p*m
            alt=grid(s,d,sg,pp,ee,wing)
            pick=[u for u in alt if abs(phase(u.tc,p,e))>CAD]
            G0=stack(alt);G1=stack(alt,True);extra=stack(pick)
            scale=np.clip((1250./(109.076*r.r))**2,1250.,9000.)
            j0,j1,ret=calendar_count(pp,ee,d)
            put('aliases',key,factor=factor,residue=m,period=pp,epoch=ee,optimistic=r.prv<=pp<=r.pem,
                conservative=r.prg<=pp<=r.pmg,d0_ratio=d/duration0(r,dict(period=pp)),**G0,z_partial=G1['z'],
                ln_partial=bf(G1['A'],G1['B'],scale),extra_n=extra['n'],extra_z=extra['z'],expected_H=ret,
                future=' '.join('%.8f'%x for x in ee+pp*np.arange(j0,j1+1)))
    for lab,y in [('fcor',a.clean.f),('sff',a.clean.s),('difference',a.clean.f-a.clean.s)]:
        y=y[use]-np.median(y[use])
        ls=LombScargle(t[use],np.clip(y,-5.*mad(y),5.*mad(y)))
        f,pwr=ls.autopower(minimum_frequency=1./90.,maximum_frequency=6.,samples_per_peak=12)
        best=f[np.argmax(pwr)]
        for m in [*range(1,19),*range(-2,-19,-1)]:
            test=m/p if m>0 else 1./(-m*p)
            put('activity',key,stream=lab,top_period=1./best,top_power=max(pwr),harmonic=m,frequency=test,
                period=1./test,power=float(ls.power(test)),cycles_apart=abs(test-best)*np.ptp(t))
    return raw
def dense_grid(a,r,v):
    # Use the exact original width ratios and prior form. Oversample offset and
    # baseline drift to resolve the long extrapolation across the two campaigns.
    rat,off,dr=np.meshgrid(DURATION,np.linspace(-.5,.5,21),np.linspace(-.7,.7,41),indexing='ij')
    rat,off,dr=(x.ravel()for x in (rat,off,dr))
    d0=duration0(r,v);dur=d0*rat
    u=np.linspace(.002,.975,41)
    w=logsumexp(-.5*(np.log(rat[:,None]/np.sqrt(1.-u*u))/.18)**2,axis=-1)-np.log(rat)
    w-=.5*(off/.24)**2+.5*(dr/.38)**2
    s=build(a.clean,protect=protection(a,r,v))
    t=s.t;mid=.5*(t[0]+t[-1]);span=np.ptp(t)
    n=0;out=[]
    for j,tc in centers(t,v['period'],v['epoch']):
        wing=max(.275,d0*3.95)
        k=abs(t-tc)<wing
        x=t[k]-tc
        if len(x)<14 or min(sum(x<-1.33*d0-CAD),sum(x>1.33*d0+CAD))<3:continue
        q=projection(x,s.sig,max(0.,s.rho))
        shift=d0*(off+dr*(tc-mid)/span)
        h=trapezoid(x[:,None]-shift,dur)
        A=np.maximum(0.,np.sum((q@h)*h,axis=0))
        B=h.T@(q@(-v['sign']*s.y[k]))
        cov=h.sum(axis=0)*CAD/(dur*.865)
        ok=(cov>=.63)&((h>.025).sum(axis=0)>=2)&(A>1.e-15)
        flags=a.marked[abs(a.marked-tc)<wing]
        if len(flags):ok&=np.min(abs(flags[:,None]-tc-shift),axis=0)>.5*(dur+CAD)
        out.append(NS(j=j,tc=tc,A=A[:,None],B=B[:,None],valid=ok,cover=cov))
    return out,rat,off,dr,w-logsumexp(w)
def quant(x,w):
    x=np.asarray(x);j=np.argsort(x);v=x[j]
    cum=np.cumsum(w[j])
    return v[np.searchsorted(cum,[.025,.16,.5,.84,.975])]
def mom(x,w):
    m=(x*w).sum()
    return m,np.sqrt((w*(x-m)**2).sum())
def recurrence(k,q,v,a,r):
    # This is conditional inference at the retained solution only. No
    # extrapolation of scores or observing windows from protected files.
    d0=duration0(r,v);t=a.clean.t;mid=.5*(t[0]+t[-1]);span=np.ptp(t)
    scale=np.clip((1250./(109.076*r.r))**2,1250.,9000.)
    for kind,data in [('original',(list(windows(a,r,v)),RAT,OFFSET,DRATE,LOGW)),
                      ('dense',dense_grid(a,r,v))]:
        events,rat,off,dr,logw=data
        p=v['period']*(1.+d0*dr/span)
        e=v['epoch']+d0*(off+dr*(v['epoch']-mid)/span)
        d=d0*rat
        # Shared local support includes partial windows for all clocks. An
        # absence of sufficient exposures is never a zero depth measurement.
        A,B=(np.stack([getattr(x,k0)[:,0]for x in events])for k0 in ('A','B'))
        valid=np.stack([x.valid for x in events])
        safe=np.where(valid.sum(axis=0)>=3,logw,-np.inf)
        for inflation in (1.,1.35):
            info=A/inflation**2;linear=B/inflation**2
            a0,b0=info.sum(axis=0),linear.sum(axis=0)
            ell=bf(a0,b0,scale)+safe
            ln=logsumexp(ell);post=np.exp(ell-ln)
            i=int(np.argmax(ell))
            assert abs(post.sum()-1.)<1.e-9
            if kind=='original' and inflation==1.:
                assert max(abs(p[i]-q.period),abs(e[i]-q.epoch),abs(d[i]-q.duration))<.00001
            key={**k,'grid':kind,'noise_factor':inflation}
            for j,ev in enumerate(events):
                train=bf(np.maximum(0.,a0-info[j]),b0-linear[j],scale)+safe
                tr=logsumexp(train)
                held=np.exp(train-tr)
                keep=valid[j]
                put('drop_cycle',key,cycle=ev.j,tc=ev.tc,ln_all=ln,ln_training=tr,increment=ln-tr,
                    trained_valid_probability=held@keep,full_valid_probability=post@keep,mean_coverage=held@ev.cover,
                    clock_sigma_d=mom(e+ev.j*p,held)[1],prior_clock_mean=held@(e+ev.j*p),
                    z_trained_mode=summary(info[j][np.argmax(train)],linear[j][np.argmax(train)])['z'])
            j0,j1,n=calendar_count(p,e,d)
            nmax=int(max(n))
            nh=np.array([post[n==i0].sum()for i0 in range(nmax+1)])
            sigmax=0.
            for j in range(int(min(j0)),int(max(j1))+1):
                z=e+j*p
                prob=post@((j0<=j)&(j<=j1))
                m,sd=mom(z,post)
                if prob>.01:sigmax=max(sigmax,sd)
                l2,l,h,u,u2=quant(z,post)
                put('timing',key,cycle=j,prob_eroded=prob,mean=m,sigma=sd,p025=l2,p16=l,median=h,p84=u,p975=u2,
                    nominal=q.epoch+j*q.period)
            n2=sum(nh[2:])
            mu_spread=mom(p,post)
            put('propagation',key,ln_all=ln,max_weight=max(post),clock_cells=len(post),
                 timing_boundary=post@((abs(off)>=max(abs(off))-1.e-6)|(abs(dr)>=max(abs(dr))-1.e-6)),
                 dur_boundary=post@((rat==min(rat))|(rat==max(rat))),period_mean=mu_spread[0],period_sigma=mu_spread[1],
                 epoch_mean=mom(e,post)[0],duration_mean=mom(d,post)[0],
                 n0=nh[0],n1=nh[1] if nmax>0 else 0.,n2plus=n2,mu_n=np.arange(nmax+1)@nh,sigma_max=sigmax)
            if kind=='dense': power(key,q,nh,sigmax)
def power(k,q,prob,timing):
    timemax=max(timing,q.timing_sigma_max)
    tf=1.+4.*timemax/q.duration
    chances=np.zeros(len(prob))
    for n,w in enumerate(prob):
        chances[:n+1]+=w*binom.pmf(np.arange(n+1),n,.8)
    assert np.isclose(chances.sum(),1.)
    m=np.arange(2,len(prob));available=chances[2:].sum()
    for trials in (2,14,34,96):
        threshold=max(4.5,norm.isf(.01/(2.*trials*tf)))
        for amp in (1.,.75):
            for noise in (.8,1.,1.35):
                single=q.single_proxy*amp/noise
                pr=chances[2:]@norm.sf(threshold-single*np.sqrt(m))
                put('power',k,nominal_trials=trials,timing_factor=tf,critical_z=threshold,amplitude=amp,relative_noise=noise,
                    single=single,at_least_two=available,p_joint=pr,p_conditional=pr/available if available>0 else np.nan)
def main():
    audit()
    if sys.argv[1:]==['--check']:
        log=json.loads((S/'sha256.json').read_bytes())
        for p,h in log.items():assert HASH(p)==h,p
        print('Immutable plan, original results and',len(log),'audit inputs and outputs verified')
        return
    if sys.argv[1:]!=['--spent-only']:raise RuntimeError('Use --spent-only or --check')
    assert shutil.disk_usage('.').free>9.3*2**30+5*2**20
    authorize(LOCK)
    def get(x):
        z=pd.read_csv(F/(x+'.csv.gz'))
        return z[z.epic.isin(EPICS)]
    ranks=get('ranks');ctx=get('context/clocks');ev=get('context/events')
    assert (len(ranks),len(ctx),sum(ctx.pass_primary))==(96,32,6)
    labels=['epic','sign','rank']
    profiles={k:NS(**row)for k,row in ctx.set_index(labels).to_dict('index').items()}
    table=roster()
    for e in EPICS:
        r=table[e]
        assert r.train==(5,) and r.test==(18,)
        a=channels(open_one(e,5));t,qm=verify_one(e,5)
        for row in ranks[ranks.epic==e].to_dict('records'):
            key={k:int(row[k])for k in labels}
            geometry(key,NS(**row),r,'original')
            if tuple(key.values())not in profiles:continue
            q=profiles[tuple(key.values())]
            q.sign=key['sign']
            geometry(key,q,r,'profile')
            if not q.pass_primary:continue
            v={k:row[k]for k in ('period','epoch','duration','sign')}
            ref=ev[(ev.epic==e)&(ev.sign==key['sign'])&(ev['rank']==key['rank'])]
            contexts(key,q,v,a,r,t,qm,ref)
            recurrence(key,q,v,a,r)
            print('Checked',key,flush=True)
    assert shutil.disk_usage('.').free>9.3*2**30+5*2**20
    for name,rec in RECS.items():
        emit(S/(name+'.csv.gz'),pd.DataFrame(rec))
        print(name,len(rec))
if __name__=='__main__':main()
