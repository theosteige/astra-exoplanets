"""Discovery-only fixed phase stress for Spectators. Never predicts or accesses a return."""
from pathlib import Path
from types import SimpleNamespace as NS
from collections import defaultdict
from itertools import combinations
import sys,json,hashlib,shutil
import numpy as np,pandas as pd
from astropy.timeseries import LombScargle
from spectators_catalog import authorize,roster,open_one,CONTROL,sha
from spectators_status import channels,flags
from spectators_history import keep,blob
from deep_kernel import build,mad,phase,CAD
from interlock_shape import duration0
from anchored_model import centers,projection,trapezoid,bf
from block19_catalog import emit
P=Path('findings/neighbor_aliases')
F=Path('findings/spectators')
R=Path('design/spectators')
AUTH='42da547ac75e7abf3a071157f161673ac4a18e448ccaaac1ca9499b9e4b7abf7'
SOURCE='ad5c2832c1f9266de66861b51e1fffaeb109032cd1bbf4faa095942bcac4cf14'
STARS={211836339:5,211840719:5,212464711:6,212572350:6,212662489:6,211331236:5,211579112:5,211916756:5}
DATA=defaultdict(list)
def put(name,info,**fields):
    DATA[name].append({**info,**fields})
def info(v):
    return dict(epic=int(v.epic),sign=int(v.sign),rank=int(v.rank),planet=v.planet)
def verify():
    if not __debug__:raise ValueError('Assertions required')
    assert sha((F/'sha256.json').read_bytes())==SOURCE and sha((R/'registration.json').read_bytes())==AUTH
    for p,h in json.loads((F/'sha256.json').read_bytes()).items():assert sha(Path(p).read_bytes())==h,p
    authorize(AUTH)
    assert set(roster())==set(STARS)
    for e,c in STARS.items():assert roster()[e].train==(c,)and c not in roster()[e].test
    assert json.loads((F/'decision.json').read_bytes())['release']=='none'
def load():
    t=pd.read_csv(F/'context/clocks.csv.gz')
    x=t[t.pass_primary].copy();x['planet']='science'
    c=pd.read_csv(F/'controls.csv')
    assert len(x)==7 and len(c)==8 and x.sign.eq(1).sum()==2
    assert t.epic.nunique()==5 and len(t)==79 and pd.read_csv(F/'ranks.csv.gz').epic.isin(set(STARS)-CONTROL).sum()==240
    assert all(c.epoch.between(2200.,2400.))and set(c.epic)==CONTROL
    c['rank']=c.planet.map({label:i+101 for i,label in enumerate(sorted(set(c.planet)))})
    cols='epic sign rank planet period epoch duration'.split()
    v=pd.concat([x[cols],c[cols]],ignore_index=True)
    assert v[['epic','sign','rank']].duplicated().sum()==0
    return v
def project(stream,tc,d,sg,window,degree=2,omit=()):
    idx=np.flatnonzero(abs(stream.t-tc)<window)
    if len(omit):idx=idx[~np.isin(idx,omit)]
    x=stream.t[idx]-tc
    h=trapezoid(x,d)
    coverage=h.sum()*CAD/(d*.865)
    core=h>.025
    wing=min(sum(x<-.5*(d+CAD)),sum(x>.5*(d+CAD)))
    A=B=0.; best=-1
    if len(x)>=12 and wing>=3 and core.any():
        w=projection(x,stream.sig,max(0.,stream.rho),degree=degree)@h
        y=-sg*stream.y[idx];A=w@h;B=w@y
        best=idx[core][np.argmax(w[core]*y[core])]
    return NS(A=A,B=B,n=int(sum(core)),wing=int(wing),covered=bool(A>1.e-15 and coverage>=.63 and sum(core)>=2),
        coverage=coverage,best=best,z=B/np.sqrt(A)if A>1.e-15 else np.nan,center=tc,ids=idx[core])
def sequence(st,p,e,d,sg,window,degree=2,omit=()):
    return [project(st,tc,d,sg,min(window,.475*p),degree,omit)for _,tc in centers(st.t,p,e)]
def sums(seq,partial=False):
    sub=[u for u in seq if u.covered or partial]
    A=sum(u.A for u in sub);B=sum(u.B for u in sub)
    return dict(n=int(sum(u.covered for u in seq)),z=B/np.sqrt(A)if A>1.e-15 else np.nan,
        depth=B/A if A>1.e-15 else np.nan,error=A**-.5 if A>1.e-15 else np.nan,ln=bf(A,B,2200.),anti=bf(A,-B,2200.))
def leave(seq):
    z=[sums(seq[:i]+seq[i+1:],True)['z']for i,u in enumerate(seq)if u.covered]
    return min([a for a in z if np.isfinite(a)],default=np.nan)
def streams(a,r,v):
    # Keep all selected centers outside the baseline training basis for the same host.
    def mask(obj):
        m=np.ones(len(obj.t),bool)
        for row in v.itertuples():
            w=max(row.duration,duration0(r,dict(period=row.period)))
            m&=abs(phase(obj.t,row.period,row.epoch))>1.61*w+CAD
        return m
    m=mask(a.clean)
    assert m.sum()>=500
    signed={name:build(a.clean,mode=name,protect=m)for name in ['full','fc','ss','plain']}
    if a.strict is not None and mask(a.strict).sum()>=500:signed['strict']=build(a.strict,protect=mask(a.strict))
    u=signed['full'];g=u.y
    clipped=np.abs(g)<=4*u.sig
    # No fitted reduction-difference outliers become additional tested anchors.
    q=NS(**vars(a.clean));q.f=a.clean.f-a.clean.s
    signed['difference']=build(q,mode='fc',protect=m)
    return signed,m
def stack_and_checks(v,r,a,S,mask,tm,qm):
    k=info(v);p=v.period;e=v.epoch;d=v.duration;sg=v.sign;st=S['full'];t=st.t
    wing=max(.275,3.95*duration0(r,dict(period=p)))
    seq=sequence(st,p,e,d,sg,wing)
    best=[q.best for q in seq if q.covered and q.best>=0]
    for j,u in enumerate(seq):
        y=tm[np.abs(tm-u.center)<.5*(d+CAD)];status=qm[np.abs(tm-u.center)<.5*(d+CAD)]
        ks=np.abs(t-u.center)<.5*(d+CAD)
        no=project(st,u.center,d,sg,wing,omit=[u.best])
        rec={**k,'index':j}
        put('events',rec,cycle=int(round((u.center-e)/p)),center=u.center,coverage=u.coverage,covered=u.covered,
            z=u.z,minus_highest=no.z,without_center=sums(seq[:j]+seq[j+1:],True)['z'],kept=u.n,bad=sum(status!=0),mission=len(y),
            flags=' '.join(map(str,status)),nearest_reset=min(abs(a.clean.reset-u.center),default=np.inf)/CAD)
        for ii in np.flatnonzero(ks):
            put('cadences',rec,t=t[ii],weight=trapezoid(np.array([t[ii]-u.center]),d)[0],full=st.y[ii],fcor=S['fc'].y[ii],sff=S['ss'].y[ii])
    def branch(label,s,omit=(),degree=2,offset=0.):
        scan=sequence(s,p,e+offset,d,sg,wing,degree,omit)
        z=sums(scan,True)
        put('variants',k,branch=label,removed=len(omit),z_partial=z['z'],ln_partial=z['ln'],worst_leave=leave(scan),**sums(scan))
    for label,st0 in S.items():branch(label,st0)
    branch('linear',st,degree=1);branch('cubic',st,degree=3);branch('half_phase',st,offset=p/2.)
    branch('each_best',st,omit=best)
    branch('clip4',st,omit=np.flatnonzero(abs(st.y)>4.*st.sig))
    reset=a.clean.reset
    if len(reset):
        ix=np.searchsorted(reset,t)
        dist=np.minimum(abs(reset[np.minimum(ix,len(reset)-1)]-t),abs(reset[np.maximum(0,ix-1)]-t))/CAD
        for every in [1,2]:branch('reset'+str(every),st,np.flatnonzero(dist<every))
    if v.planet=='science':
        ids=[j for u in seq if u.covered for j in u.ids]
        for count in [1,2]:
            if len(ids)<count:continue
            def sdrop(z):
                seq0=[project(st,u.center,d,sg,wing,omit=z)if np.isin(z,u.ids).any()else u for u in seq]
                return sums(seq0,True)['z']
            c=min(combinations(ids,count),key=sdrop)
            branch('worst'+str(count),st,omit=c)
            put('deletions',k,n=count,bkjd=' '.join('%.10f'%t[i]for i in c),signed_score=sdrop(c))
    for m in (1,2,3,4,5,6,-2,-3):
        for res in range(-m if m<0 else 1):
            pp=p/m if m>0 else p*(-m)
            ee=e+p*res
            g=sequence(st,pp,ee,d,sg,wing)
            jump=[u for u in g if abs(phase(u.center,p,e))>CAD]
            base=sequence(st,p,e,d,sg,min(wing,.475*pp))
            alt=sums(g,True);primary=sums(base,True)
            extra=sums(jump)
            put('aliases',k,division=m,residue=res,period=pp,epoch=ee,total=len(g),n_extra=extra['n'],z_extra=extra['z'],
                ln_primary=primary['ln'],ln_alt=alt['ln'],ln_difference=alt['ln']-primary['ln'],z_partial=alt['z'],
                n_primary=primary['n'],optimistic=r.prv<=pp<=r.pem,conservative=r.prg<=pp<=r.pmg,**sums(g))
    for label,y in [('fcor',a.clean.f),('sff',a.clean.s),('difference',a.clean.f-a.clean.s)]:
        t=st.t[mask];h=y[mask]-np.median(y[mask]);h=np.clip(h,-5.*mad(h),5.*mad(h))
        ls=LombScargle(t,h)
        grid,pwr=ls.autopower(minimum_frequency=1./90.,maximum_frequency=6.,samples_per_peak=12)
        peak=grid[np.argmax(pwr)]
        for mult in [*range(1,19),*range(-2,-19,-1)]:
            rate=mult/p if mult>0 else 1./(-mult*p)
            put('activity',k,stream=label,peak_period=1./peak,peak_power=max(pwr),multiplier=mult,period=1./rate,power=float(ls.power(rate)),n_bins=abs(rate-peak)*np.ptp(t))
def alternating(v,streams0,mask):
    # This comparison is motivated by the measured periods at 212464711.
    # Omit the original selected windows even for off-phase controls.
    a=v[(v['rank']==1)&(v.sign==1)].iloc[0]
    b=v[(v['rank']==7)&(v.sign==-1)].iloc[0]
    assert a.epic==b.epic==212464711
    tA=a.period/4.;tB=b.period/5.;p=.5*(tA+tB);ta=a.epoch;tb=b.epoch+1.5*p
    assert abs(ta-tb)<.05
    trials=[('dip',tA,ta,a.duration),('mid',p,.5*(ta+tb),.5*(a.duration+b.duration)),('rise',tB,b.epoch+1.5*tB,b.duration)]
    for model,period,epoch,d in trials:
        for method,st in streams0.items():
            if method=='strict':continue
            assert len(mask)==len(st.t)
            for shift in (range(96)if model=='mid'and method=='full'else [0]):
                e=epoch+shift*period/96.
                h=dict(model=model,stream=method,shift=shift,period=period,epoch=e,duration=d)
                for scope in (('all','without_selection')if shift==0 else ('without_selection',)):
                    omit=np.flatnonzero(~mask)if scope=='without_selection'else []
                    g=[]
                    for j,tc in centers(st.t,.5*period,e):
                        sg=(-1 if j%2 else 1)
                        u=project(st,tc,d,sg,.355,omit=omit);u.sg=sg
                        if shift==0:
                            put('alternating_events',h,scope=scope,cycle=j,center=tc,sign=sg,
                                covered=u.covered,coverage=u.coverage,z=u.z,n=u.n)
                        g.append(u)
                    for sub in [0,1,-1]:
                        rows=[u for u in g if sub in (0,u.sg)]
                        z=sums(rows);whole=sums(rows,True)
                        put('alternating',h,scope=scope,sign=sub,cycles=len(rows),z_partial=whole['z'],
                            min_delete=leave(rows),positive=sum(u.z>0 for u in rows if u.covered),**z)
def main():
    verify()
    root=P/'protocol.json'
    if sys.argv[1:]==['--freeze']:
        assert not root.exists()
        from datetime import datetime,timezone
        inputs=[Path(__file__).relative_to(Path.cwd()),P/'PROTOCOL.md',F/'sha256.json',R/'registration.json']
        keep(root,blob(dict(utc=datetime.now(timezone.utc).isoformat(),inputs={str(p):sha(p.read_bytes())for p in inputs},
            source=SOURCE,previous_visits=STARS,scope='Earlier discovery observations only. No other data.')))
        print('Seal',sha(root.read_bytes()));return
    assert len(sys.argv)==3 and sha(root.read_bytes())==sys.argv[2]
    for p,h in json.loads(root.read_bytes())['inputs'].items():assert sha(Path(p).read_bytes())==h,p
    if sys.argv[1]=='--check':
        doc=json.loads((P/'sha256.json').read_bytes())
        for p,h in doc.items():assert sha(Path(p).read_bytes())==h,p
        print('Verified',len(doc),'supplement files and original Spectators hashes without new measurements');return
    if sys.argv[1]!='--spent-only':raise RuntimeError('Use --check, --freeze or --spent-only')
    assert shutil.disk_usage('.').free>10*2**30+5*2**20
    x=load()
    for e,v in x.groupby('epic'):
        # The fifth survey visit has no passing clock, so it is never opened here.
        c=STARS[e];r=roster()[e]
        assert (c,r.test)in ((5,(18,)),(5,(16,)),(6,(17,)))
        data=open_one(int(e),c);tm,qm,z=flags(data);a=channels(data)
        series,m=streams(a,r,v)
        for pair in v.itertuples(index=False):
            stack_and_checks(pair,r,a,series,m,tm,qm)
        if e==212464711:alternating(v,series,m)
        print('Audited',e,len(v),flush=True)
    assert len(DATA['aliases'])==15*11 and len(DATA['alternating'])==3*(3*4*2+95)
    assert shutil.disk_usage('.').free>10*2**30+5*2**20
    for name,items in DATA.items():
        emit(P/(name+'.csv.gz'),pd.DataFrame(items))
    print('Recorded',len(DATA),'tables from',len(x),'signed fixed clocks')
if __name__=='__main__':main()
