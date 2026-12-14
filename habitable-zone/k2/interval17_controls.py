"""Paired controls and timing recovery on spent visits only. No web access."""
from pathlib import Path
from time import monotonic
import sys,math,json,gzip,io,csv
from types import SimpleNamespace as NS
import numpy as np
from interval17_guard import blob,sha,digest,pin,rows,write,R,C5,TARGET,POSITIVES
from interval17_data import authorized,positive,analog
from interval17_plan import models,ALPHA,FAMILY
from interval17_score import evaluate,prep,shape,expected,shifted
OUT=R/'calibration'
OFF=tuple(range(-6,6))
VARS=('actual','matched','matched70')
def encoded(v):
    if isinstance(v,(float,np.floating)):
        if not math.isfinite(v):raise ValueError(v)
        return '%.12g'%v
    return v
def emit(path,data):
    keys=list(dict.fromkeys(k for row in data for k in row))
    f=io.StringIO();u=csv.DictWriter(f,keys,lineterminator='\n');u.writeheader()
    for a in data:u.writerow({k:encoded(v)for k,v in a.items()})
    b=f.getvalue().encode()
    if path.suffix=='.gz':b=gzip.compress(b,6,mtime=0)
    pin(path,b)
def meta(s):
    v=prep(s);a=dict(s.meta)
    if v is not None:a.update(sf=v.sf,ss=v.ss,rf=v.rf,rs=v.rs)
    return a
def positives():
    p={k:positive(*k)for k in POSITIVES};out=[]
    previous=rows(Path('findings/twovisit/controls.csv'))
    for b in rows(C5/'clocks.csv'):
        e=int(b['epic']);n=b['planet'];q0,=[a for a in previous if a['sign']=='1'and a['planet']==n]
        for (epic,c),r in p.items():
            if epic!=e:continue
            s=prep(r);q=NS(duration=float(b['duration']),period=float(b['period']),epoch=float(b['epoch']),
                depth=float(q0['shape_depth']),err=float(q0['error']),dt=np.array([0.]),weight=np.array([1.]),k=np.array([0]))
            # Both visits are checked independently on an unchanged absolute epoch.
            z=np.arange(math.ceil((s.t[0]-q.epoch)/q.period),math.floor((s.t[-1]-q.epoch)/q.period)+1)
            t=q.epoch+q.period*z
            for (x,_),g in evaluate(s,q,centers=t[None,:],known=True):
                out.append(dict(epic=e,campaign=c,planet=n,period=q.period,epoch=q.epoch,duration=q.duration,
                    expected_events=len(t),prior_observed_depth=q.depth,**x))
    emit(OUT/'known.csv',out)
    return list(map(meta,p.values())),out
def weighted(a):
    return float(a['weighted_score'])if a['weighted_score']not in ('',None)else -np.inf
def nulls(s,q):
    out=[];trials=[];sync=[]
    for j in OFF:
        score=evaluate(s,q,offset=shifted(q,j))
        for (r,_),_g in score:
            out.append(dict(analog=s.epic,clock=q.epic,phase=j,**r))
        g=score[0][1]
        for i,k in enumerate(q.k):
            # z and expected_z suffice to recover the Gaussian likelihood and
            # the error at each bin for both signs. Cases with n<2 cannot pass.
            trials.append(dict(analog=s.epic,clock=q.epic,phase=j,index=k,n=g.n[i],z=g.z[i],expected_z=g.mu[i]))
            if j==0:
                for l,t in enumerate(g.center[i]):
                    if not g.good[i,l]:continue
                    sync.append(dict(analog=s.epic,clock=q.epic,index=k,cycle=q.cycles[l],z=g.b[i,l]/np.sqrt(g.a[i,l])))
    return out,trials,sync
def empirical(r,ref):
    peers=[w for w in ref if int(w['sign'])==r['sign'] and weighted(w)>-np.inf]
    stars={w['analog']for w in peers}
    hits=[w for w in peers if weighted(w)>=weighted(r)-1.e-8]
    return dict(n_reference=len(peers),n_higher=len(hits),empirical=(1+len(hits))/(1+len(peers)),
        clusters=len(stars),higher_clusters=len({w['analog']for w in hits}))
def injections(s,q):
    out=[]
    seed=int(sha(('frozen timing 17:%d:%d'%(s.epic,q.epic)).encode())[:12],16)
    rng=np.random.default_rng(seed);delta=rng.normal()*q.sigma;residual=rng.normal()*q.cond
    tc=expected(q,[delta])[0]+(q.cycles-q.mid)*residual
    h=shape(s.t[None,:]-tc[:,None],q.duration).sum(axis=0)
    for case in VARS:
        scale=(s.sf/q.sigma_f6 if case!='actual'else 1.)
        attenuation=(.7 if case=='matched70'else 1.)
        alt=NS(**vars(q));alt.depth*=scale;alt.err*=scale
        amplitude=alt.depth*attenuation
        for sign in (1,-1):
            b=prep(s,s.f-sign*amplitude*h,s.s-sign*.89*amplitude*h)
            result=evaluate(b,alt)
            # One forecast chosen on each sign. Never optimize proximity to the injection.
            for (r,_),g in result:
                idx=g.dip.i if r['sign']==1 else g.rise.i
                diff=float(np.max(abs(tc-g.center[idx])))
                matched=bool(r['sign']==sign and diff<=.5*q.duration)
                out.append(dict(analog=s.epic,clock=q.epic,scenario=case,polarity=sign,input_depth=amplitude,
                    scale=scale,delta=delta,residual=residual,max_dt=diff,match=matched,hit=bool(matched and r['supported']),**r))
    return out
def gates(known,rows0,inj,n):
    key={x['planet']for x in known};assert len(key)==7
    h={x['planet']for x in known if x['supported']and x['sign']==1}
    inverted=[x['planet'] for x in known if x['supported'] and x['sign']==-1]
    print('known',sorted(h),'inversions',inverted)
    cp=len(h)>=5 and any(a.startswith('K2-343')for a in h)and 'K2-124 b'in h and not inverted and n>=30
    ans={};table=[]
    for q in models().values():
        z=[r for r in rows0 if r['clock']==q.epic]
        valid=bool(cp)
        for sign in (1,-1):
            a=[w for w in z if w['sign']==sign];b=[w for w in a if w['adequate']]
            assert len(a)==len(OFF)*n
            false=sum(w['supported']for w in b)
            condition=bool(len(b)>=200 and false<=.02*len(b));valid&=condition
            print(q.epic,sign,'null',len(a),'eligible',len(b),'accepted',false)
            for case in VARS:
                x=[w for w in inj if w['clock']==q.epic and w['polarity']==sign and w['sign']==sign and w['scenario']==case]
                assert len(x)==n
                hit=sum(w['hit']for w in x)
                if case=='matched':valid&=hit>=1
                table.append(dict(clock=q.epic,polarity=sign,scenario=case,allocated=45,usable=n,
                     nominal=n*len(OFF),eligible_null=len(b),accepted_null=false,
                     matched_bin=sum(w['match']for w in x),tail_pass=sum(w['p_family']<=ALPHA for w in x),
                     local=sum(w['local_pass']for w in x),supported=sum(w['supported']for w in x),
                     recovery=hit,wrong_peak=sum(w['supported'] and not w['match']for w in x),
                     inverted=sum(w['supported']for w in inj if w['scenario']==case and w['clock']==q.epic and w['polarity']==sign and w['sign']!=sign),
                     median_coverage=np.median([w['coverage']for w in x]),median_predicted=np.median([w['power']for w in x])))
        ans[q.epic]=bool(valid)
    emit(OUT/'rates.csv',table);pin(OUT/'gate.json',blob(dict(eligible=ans,positive=len(h),inverted=len(inverted),hosts=n)))
    print('prospective eligibility',ans)
def run():
    tic=monotonic();a=authorized()
    k,known=positives();null=[];inj=[];n=0;trials=[];sync=[]
    for i,e in enumerate(sorted(a)):
        r=analog(e);k.append(meta(r));s=prep(r)
        if s is None:continue
        n+=1
        for q in models().values():
            v,u,p=nulls(s,q);null.extend(v);trials.extend(u);sync.extend(p)
            inj.extend(injections(s,q))
        if n%5==0:print('analogs',n,round(monotonic()-tic,1),flush=True)
    emit(OUT/'visits.csv',k);emit(OUT/'null.csv.gz',null);emit(OUT/'grid.csv.gz',trials);emit(OUT/'injections.csv.gz',inj)
    emit(OUT/'synchronous.csv.gz',sync)
    gates(known,null,inj,n)
    print('elapsed',round(monotonic()-tic,2))
if __name__=='__main__':run()
