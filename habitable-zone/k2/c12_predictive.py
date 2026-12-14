"""Conditional, integrated C12 prediction for EPIC 245940514. No archive I/O."""
from pathlib import Path
from functools import lru_cache
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from block19_kernel import CAD,mad,shape
from joint import win
from gap_projection import precision

EPIC=245940514
BASE=Path('findings/windings')/str(EPIC)
LOCK=BASE/'test_design'
RESULT=BASE/'interior'
LEFT=2933.581411864
RIGHT=2952.581411864
A=LEFT+.25
B=RIGHT-.25
TREF=2941.607
W=B-A
PRIMARY=(2,4,6,8)
VARIANTS={'main':(1,'soft',1.,0.),'raw':(1,'full',1.,0.),
          'curve':(2,'soft',1.20,0.),'excise':(1,'hard',1.,0.),'jitter':(1,'soft',1.,.010)}
PRIORS=('rank','equal','shape_flat')
ORDER=tuple(range(1,9))


@lru_cache(maxsize=8)
def forecasts(mode='main',stride=1):
    x=pd.read_csv(BASE/'models.csv');x=x[x['mode']=='soft'].set_index('n')
    y=pd.read_csv(BASE/'posterior.csv.gz')
    rng=np.random.default_rng(744332)
    weights={name:x.loc[list(ORDER),'w_'+name].to_numpy()for name in PRIORS}
    assert all(abs(v.sum()-1)<1.e-9 for v in weights.values())
    groups={};common=[];wcommon=[]
    for n in ORDER:
        f=y[y.n==n];assert len(f)==1024
        e,p,d,g,h=f[['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm']].to_numpy().T
        use=np.arange(stride//2,len(e),stride);data=[]
        for j in range(1,n):
            t=e+j*p
            covered=(t-.5*d>A)&(t+.5*d<B)
            if not covered.any():continue
            assert covered.all()
            shifted=t+VARIANTS[mode][-1]*np.clip(rng.standard_normal(len(e)),-2.,2.)
            pivot=np.median(t)
            q=SimpleNamespace(n=n,j=j,pivot=pivot,t=shifted[use],d=d[use],g=g[use],h=h[use])
            assert np.max(abs(q.t-pivot)+q.d*.5+CAD*.5)<.137
            data.append(q)
            if n in PRIMARY and j==n//2:
                common.append(q)
                wcommon.append(weights['rank'][n-1])
        assert len(data)==(0 if n==1 else 1 if n<=4 else 2)
        groups[n]=data
    assert len(common)==4
    return SimpleNamespace(weights=weights,groups=groups,m=len(use),common=common,mass=sum(wcommon),
                            wc=np.array(wcommon)/sum(wcommon),mode=mode)


def training(t,y):
    t=np.asarray(t);y=np.asarray(y)
    assert len(t)==len(y)and len(t)>100 and np.all(np.diff(t)>1.5e-2)
    assert t.min()>A-1.e-8 and t.max()<B+1.e-8
    assert np.isfinite(t).all()and np.isfinite(y).all()
    gap=np.diff(t)>1.5*CAD
    near=np.r_[gap,False]|np.r_[False,gap]
    white=max(8.,mad(np.diff(y)[~gap])/np.sqrt(2.))
    return SimpleNamespace(t=t,y=y,gap=near,sig=white)


def window(obs,center,mode):
    degree,rule,scale,jitter=VARIANTS[mode]
    # Outer polynomial and clipping are blind to flux within 0.145 d.
    w=win(obs.t,obs.y,obs.sig,center,.172,degree,2.70)
    if w is None:return None
    ix=np.searchsorted(obs.t,w.x+center-.1*CAD)
    assert np.max(abs(obs.t[ix]-w.x-center))<1.e-7
    affected=np.flatnonzero(obs.gap[ix])
    mat=w.K if rule=='full' else precision(w.K,affected,3.*w.sig**2 if rule=='soft'else np.inf)
    mat=mat/scale**2
    use=abs(w.x)<.145
    if not use.any():return None
    return SimpleNamespace(x=w.x[use],k=mat[use][:,use],ky=(mat@w.y)[use],gap=obs.gap[ix][use],
                 white=w.sig,red=w.red,clip=w.reject)


def templates(x,group,center):
    dt=group.t-center
    assert np.max(abs(dt)+.5*group.d+.5*CAD)<.145
    return shape(x[None,:]-dt[:,None],group.d[:,None],group.g[:,None])


def event(obs,g,offset,mode):
    anchor=A+((g.pivot-A+offset)%W)
    f=window(obs,anchor,mode)
    zero=np.zeros_like(g.d)
    if f is None:return zero,zero,zero,False
    h=templates(f.x,g,g.pivot)
    area=CAD*np.sum(h,axis=1)/((1.-g.g)*g.d)
    z=-h@f.ky
    info=np.sum((h@f.k)*h,axis=1)
    info=np.maximum(info,0.)
    return z,info,area,True


def fixed(obs,fc,offset=0.):
    """Averaged profile for the common center shared by the two favored periods."""
    center=A+((TREF-A+offset)%W)
    f=window(obs,center,fc.mode)
    if f is None:return dict(valid=False,area=0.,n=0,z=0.,leave=0.,ratio=0.,coverage=0.)
    h0=[];depth=0.;area=0.;coverage=0.
    for g,w in zip(fc.common,fc.wc):
        m=templates(f.x,g,TREF)
        h0.append(np.mean(m*g.h[:,None],axis=0)*w)
        depth+=np.mean(g.h)*w
        a=m.sum(axis=1)*CAD/((1.-g.g)*g.d)
        area+=w*np.mean(a);coverage+=w*np.mean(a>=.55)
    h=np.sum(h0,axis=0)/depth
    core=h>.08
    z=-h@f.ky;k=f.k@h;s=k@h
    if s<1.e-18:return dict(valid=False,area=area,n=int(core.sum()),z=0.,leave=0.,ratio=0.,coverage=coverage)
    diag=np.diag(f.k)
    cand=core&(diag>1.e-16)
    drop_s=s-k[cand]**2/diag[cand]
    drop_z=z+k[cand]*f.ky[cand]/diag[cand]
    use=drop_s>1.e-20
    leave=min(drop_z[use]/np.sqrt(drop_s[use]))if use.any()else 0.
    return dict(valid=True,area=area,coverage=coverage,n=int(core.sum()),adjacent=int(np.sum(core&f.gap)),z=z/np.sqrt(s),
        depth=z/s,se=s**-.5,prediction=depth,ratio=z/(s*depth),leave=leave,white=f.white,red=f.red,
        clip=f.clip,max_fraction=np.max(h**2)/(h@h),center=center)


def measure(obs,fc,offset=0.,detailed=False):
    model=[];ev=[]
    for n,groups in fc.groups.items():
        num=np.zeros(fc.m);info=np.zeros(fc.m)
        for g in groups:
            u,v,a,ok=event(obs,g,offset,fc.mode)
            num+=u*g.h;info+=v*g.h**2
            if detailed:
                ev.append(dict(n=n,j=g.j,center=g.pivot,valid=ok,area=float(a.mean()),coverage=np.mean(a>=.55),
                    z=u.mean()/np.sqrt(v.mean())if v.mean()>1.e-18 else 0.,ppm=u.mean()/v.mean()if v.mean()>1.e-18 else 0.,
                    model_ppm=g.h.mean(),model_info=np.mean(v*g.h**2)))
        ll=np.array([logsumexp(s*num-.5*info)-np.log(fc.m)for s in (1.,-1.)])
        model.append(ll)
    a=np.asarray(model)
    mixture={};aliases=[]
    for name,w in fc.weights.items():
        x=np.log(w[:,None])+a
        ll=logsumexp(x,axis=0)
        mixture[name]=ll
        if detailed:
            cond=np.exp(x-ll)
            for j,n in enumerate(ORDER):
                aliases.append(dict(prior=name,n=n,initial=w[j],log_dim=a[j,0],log_bright=a[j,1],
                                    dim=cond[j,0],bright=cond[j,1]))
    if detailed:return mixture,aliases,ev
    return mixture


def phase_rank(obs):
    """Systematic one-eighth thinning, identical at zero and every shifted center."""
    fc=forecasts(stride=8)
    base=measure(obs,fc)
    shifts=W*np.arange(-480,481)/961.
    shifts=shifts[abs(shifts)>.50]
    rows=[]
    for offset in shifts:
        ll=measure(obs,fc,float(offset))
        z=fixed(obs,fc,offset)
        rows.append(dict(offset=offset,valid=z['valid'],coverage=z['coverage'],area=z['area'],n=z['n'],
             z=z['z'],dim=ll['rank'][0],bright=ll['rank'][1],equal_dim=ll['equal'][0],equal_bright=ll['equal'][1]))
    df=pd.DataFrame(rows)
    eligible=df.valid&(df.n>=3)&(df.coverage>=.80)
    result=dict(total=len(df),eligible=int(eligible.sum()))
    for name in ('rank','equal'):
        for i,label in enumerate(('dim','bright')):
            key=label if name=='rank'else name+'_'+label
            v=base[name][i]
            values=df[key]
            result[key+'_log_subsample']=v
            result[key+'_rank']=(1+int(sum(values>=v)))/(len(df)+1)
            result[key+'_rank_good']=(1+int(sum(eligible&(values>=v))))/(int(eligible.sum())+1)
    return result,df


def adjudicate(obs,with_phase=True):
    common=[];prior=[];rows=[];results={}
    for mode in VARIANTS:
        fc=forecasts(mode)
        ll,aliases,events=measure(obs,fc,detailed=True)
        ab=fixed(obs,fc)
        a=dict(mode=mode,**ab)
        for key,vals in ll.items():
            a[key+'_dim']=vals[0];a[key+'_bright']=vals[1]
        results[mode]=a;common.append(a)
        prior.extend(dict(mode=mode,**r)for r in aliases)
        rows.extend(dict(mode=mode,**r)for r in events)
    if with_phase:
        ranks,off=phase_rank(obs)
    else:ranks,off=None,None
    v=results['main']
    supported=bool(v['valid']and v['n']>=3 and v['coverage']>=.8)
    nominal=supported and v['z']>=4.0 and v['leave']>=2.40 and .40<=v['ratio']<=1.75
    mixture=min(v['rank_dim'],v['equal_dim'])>=np.log(100.)and max(v['rank_bright'],v['equal_bright'])<=0.
    stable=all(results[m]['z']>=2.5 and results[m]['rank_dim']>0. for m in ('raw','curve','jitter'))
    isolated=results['excise']['valid']and results['excise']['z']>=1.8
    phase=(ranks is not None and ranks['eligible']>=360 and max(ranks['dim_rank'],ranks['dim_rank_good'],
              ranks['equal_dim_rank'],ranks['equal_dim_rank_good'])<=.005)
    summary=dict(supported=supported,nominal=bool(nominal),mixture=bool(mixture),stable=bool(stable),
        isolation=bool(isolated),phase=bool(phase),evaluated=with_phase,
        recovered=bool(nominal and mixture and stable and isolated and phase),ranks=ranks)
    return summary,pd.DataFrame(common),pd.DataFrame(prior),pd.DataFrame(rows),off
