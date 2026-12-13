"""Aperture/overlap stress tests. Shared photons across extractions are NOT independent.
Catalog signals refit outside prospective transits. Evaluate fixed new clock with
known planets subtracted, jointly profiled, or masked. No mask around new dips.
"""
from multi_known import *
from ffi_forecast import SV
from sparse_follow import LOC
from hip_auxlikelihood import qnorm
from scipy.special import logsumexp,softmax
from pathlib import Path
CR=U/'reductions';CR.mkdir(exist_ok=True)
@lru_cache(48)
def lc2(t,s,mode='pdc'):
    if mode in ('pdc','sap'):
        return lc(t,s,mode) if s not in star(t).full else None
    if mode.startswith('qlp'):
        if not (LOC/str(t)/f'qlp-s{s:04d}.fits').exists():return
        a=qlp(t,s)
        key='DET_FLUX' if 'DET_FLUX'in a else 'KSPSAP_FLUX'
        field=dict(qlp=key,qlp_sap='SAP_FLUX',qlp_sml=key+'_SML',qlp_lag=key+'_LAG',qlp_sys='SYS_RM_FLUX')[mode]
        if field not in a:return
        err=a.get(key+'_ERR',np.ones_like(a['TIME']))
        dt=round(np.nanmedian(np.diff(a['TIME']))*86400.)/86400.
        fac=1.
    else:
        f=Path('data/focused')/str(t)/f'fast_{s}.npz' if mode.startswith('fast') else SV/str(t)/f'spoc_s{s:04d}.npz'
        if not f.exists():return
        with np.load(f) as aa:a=dict(aa)
        h=json.loads(f.with_suffix('.json').read_bytes())
        meta=h.get('meta',h)
        field='SAP_FLUX' if mode.endswith('_sap')else 'PDCSAP_FLUX'
        dt=meta['TIMEDEL'];fac=meta['CROWDSAP'] if field=='SAP_FLUX'else 1.
        err=a.get(field+'_ERR',np.ones_like(a['TIME']))
    x=a['TIME'].astype('d');y=a[field].astype('d');e=err.astype('d')
    q=a['QUALITY'].astype('i8')
    if not(np.any(np.isfinite(x)) and np.any(np.isfinite(y))):return
    if np.sum(e>0)<4:e=np.ones_like(e)
    ok=np.isfinite(x+y+e)&(e>0)&(y>0.)
    return SimpleNamespace(t=x,y=y,e=e,qual=q,ok=ok&(q==0),valid=ok,dt=dt,fac=fac,s=s,a=a,mode=mode,lo=np.nanmin(x),hi=np.nanmax(x))
@lru_cache(None)
def others_k(t):
    if t==G: return []
    return known(t)
def template(q,dt,exp):
    ok=abs(dt)<.57*q.days+.5*exp
    g=np.zeros_like(dt)
    if ok.any():g[ok]=-transit(dt[ok],q.period,q.k,q.b,q.days,q.u,q.v,exp,n=min(51,max(3,int(exp*1440.)|1)))/q.depth
    return g
def prepare_known(w,how='sub',margin=.90):
    """sub = prediction, free = independent depth per visit, robust = independent
    depth plus edge freedom, cut = suppress all overlapping samples."""
    t=w.tic
    w=copy(w);w.y=w.y.copy();w.X=w.X.copy()
    gmask=np.zeros(w.n,bool)
    w.extra=0;w.overlap=0;w.separation=100.;w.names=[]
    for q in others_k(t):
        ph=delta(w.t,q.period,q.epoch)
        g=template(q,ph,w.dt)
        if not np.any(g>.025):continue
        w.extra+=1
        w.names.append(q.label)
        w.separation=min(w.separation,abs(delta(w.tc,q.period,q.epoch))*24)
        w.overlap+=sum((g>.025)&(abs(w.x)<.5*w.d))
        if how in ('free','robust'):
            w.X=np.column_stack([w.X,g])
            if how=='robust':
                sh=6./1440.
                for g1 in (template(q,ph-sh,w.dt),template(q,ph+sh,w.dt)):
                    u=np.column_stack([w.X,g1])
                    if np.linalg.matrix_rank(u,tol=.03)==u.shape[1]:w.X=u
        elif how=='sub':w.y+=q.depth*g
        elif how=='cut':gmask|=abs(ph)<margin*q.days
        elif how!='none':raise ValueError(how)
    if t==G:
        gmask|=(abs(delta(w.t,29.35125,3202.519))<.31)|(abs(w.t-1364.629)<.27)
    if gmask.any():
        for field in ('x','y','err','t','X'):setattr(w,field,getattr(w,field)[~gmask])
        w.n=len(w.t);w.inside=sum(abs(w.x)<w.d*.5)
    if w.n<w.X.shape[1]+5 or np.linalg.matrix_rank(w.X)!=w.X.shape[1]:return
    return w
def rvisits(t,mode='pdc',how='sub',q=None,degree=1,extend=False,binwin=None,width=3.,skip=(),filter_mask=False):
    q=q or cand(t)
    for s in sorted(star(t).secs+star(t).full):
        v=lc2(t,s,mode)
        if v is None:continue
        wbin=(6 if mode.startswith('fast') else 1) if binwin is None else binwin
        for i in cycles(v,q.period,q.epoch,q.days):
            if i in skip:continue
            tc=q.epoch+i*q.period
            w=vis(v,t,tc,q.days,i,fac=0.,policy='extend'if extend else 'clean',binwin=wbin,width=width,degree=degree)
            if w is None:continue
            if filter_mask and w.flagcount==0:continue
            w=prepare_known(w,how)
            if w is None or w.inside<2:continue
            g=template(q,w.x,w.dt)
            if sum(g>.2)<2:continue
            w.g=g;w.coverage=g@g*w.dt/q.days
            yield w
def getcurve(w,red='reference'):
    # Use just the quadratic coefficients, sum the mixtures over the joint depth.
    Y=np.column_stack([w.y,w.g])
    L=[]
    for amp,rho in grid(red):
        const,f=projector(w.x,w.X,w.err,amp,rho)
        r,h=f(Y).T
        L.append([const-.5*(r@r),-r@h,h@h])
    L=np.array(L);L[:,0]-=logsumexp(L[:,0]);return L
def joint(curves,dep):
    on=np.linspace(-dep*2.,dep*4.,1441)
    ll=sum(logsumexp(l[:,0,None]+l[:,1,None]*on[None,:]-.5*l[:,2,None]*on[None,:]**2,axis=0) for l in curves)
    w=softmax(ll)
    a,b,c=np.interp([.158655,.5,.841345],np.cumsum(w)-.5*w,on)
    return dict(n=len(curves),joint_dep=b,joint_se=.5*(c-a),z=b/(.5*(c-a)),atref=np.interp(dep,on,ll),best=ll.max())
def run(t):
    m=cand(t);rows=[];sums=[]
    for mode in ['pdc','sap','fast','fast_sap','spoc','spoc_sap','qlp','qlp_sap','qlp_sml','qlp_lag','qlp_sys']:
        for how in (['sub','free','cut','robust','none']if mode in ('pdc','sap')and t!=G else ['sub','free'] if mode in ('fast','qlp')and t!=G else ['sub']):
            for ext in ([False,True] if mode in ('pdc','sap')and how=='sub' else [False]):
                tag=dict(tic=t,mode=mode,how=how,extend=ext)
                curves=[]
                for w in rvisits(t,mode,how,extend=ext):
                    L=getcurve(w)
                    curves.append(L)
                    z=evaluate(w,m.depth,model=w.g)
                    rows.append(dict(**tag,**{k:v for k,v in z.items()if k!='tic'},extra=w.extra,overlap=w.overlap,sep_hours=w.separation,coverage=w.coverage))
                if curves:
                    r=joint(curves,m.depth);sums.append(dict(**tag,**r))
                    print(t,mode,how,ext,*[round(v,2)for v in r.values()],flush=True)
    pd.DataFrame(rows).to_csv(CR/f'{t}_events.csv',index=False)
    pd.DataFrame(sums).to_csv(CR/f'{t}_combined.csv',index=False)
if __name__=='__main__':
    for t in map(int,sys.argv[1:]):run(t)

