"""Search signed discovery rows and test the search maximum under three null models."""
from qr_model import *
def period_grid(r,a):
    low=1./num(r['pout']);high=1./num(r['pin'])
    f=np.linspace(low,high,1+max(256,int(np.ceil((high-low)*np.ptp(a.t)*28.))))
    return f
def response(a,m,f):
    z,b,c=scan(m,f);j=int(z.argmax());p=1./f[j]
    amp=np.hypot(b[j],c[j]);mass=amp/K(1.,p,num(a.r['mass']))
    return dict(p=p,gain=z[j],amplitude=amp,mass=mass,phase=np.arctan2(c[j],b[j]),fraction=z[j]/(m.res@m.res),a=b[j],b=c[j])
def broad(a,m):
    lo=1./max(np.ptp(a.t)*1.5,2*num(a.r['pout']));hi=5.
    f=np.linspace(lo,hi,int(np.ceil(m.span*10*(hi-lo)))+1)
    fields=[]
    for block in np.array_split(f,int(np.ceil(len(f)/1024))):fields.append(np.array(scan(m,block)))
    z,b,c=np.hstack(fields);pick=[];mask=np.ones(len(f),bool)
    for j in range(12):
        if not mask.any():break
        idx=int(np.where(mask,z,-np.inf).argmax());p=1/f[idx]
        pick.append(dict(id=a.v,rank=j+1,p=p,f=f[idx],gain=z[idx],amplitude=np.hypot(b[idx],c[idx]),
                         in_hz=int(num(a.r['pin'])<=p<=num(a.r['pout']))))
        mask&=abs(f-f[idx])>.9/m.span
    return pick
def stress(a,p):
    rows=[]
    for i in np.unique(a.n):
        b=subset_data(a,a.n!=i);m=residual(b)
        q=fixed(m,p);rows.append(dict(id=a.v,drop=i,P=p,**q))
    return rows
def null(a,m,f,p,variant,draws):
    # Conditional white innovations and two empirical wild-bootstrap baselines.
    # Normalize by the residual power of each draw to reduce scale sensitivity.
    C,S,_,_,_=basis(m,f)
    target=p['fraction'];z=m.res;Q=m.Q
    rng=np.random.default_rng(298732+int(a.v[1:]))
    out=[]
    for name in ['white_conditional','night_wild','week_wild']:
        groups=a.n if name=='night_wild'else np.array([np.floor((a.t[a.n==n].mean()-a.t0)/7.)for n in a.n])
        _,ix=np.unique(groups,return_inverse=True);n=int(ix.max()+1);hits=0
        maxima=[]
        for start in range(0,draws,256):
            size=min(256,draws-start)
            if name=='white_conditional':y=rng.normal(size=(size,len(a.t)))
            else:
                signs=rng.integers(0,2,(size,n))*2.-1.
                y=signs[:,ix]*z
            y-=y@Q@Q.T
            if name=='week_wild'and np.any(np.diff(a.n)==0):
                # Always give one full night the same weight even at a 7 d boundary.
                assert all(len(set(ix[a.n==night]))==1 for night in set(a.n))
            st=np.max((y@C)**2+(y@S)**2,axis=1)/np.maximum(np.sum(y*y,axis=1),1.e-20)
            maxima.extend(st.tolist())
            hits+=int((st>=target-1.e-12).sum())
        prob=(1+hits)/(1+draws)
        out.append(dict(id=a.v,model=variant,reference=name,draws=draws,blocks=n if name!='white_conditional'else '',peak=p['p'],stat=target,
            null95=np.quantile(maxima,.95),null99=np.quantile(maxima,.99),hits=hits,p=prob,bonf3=min(1.,3*prob)if variant=='main'else ''))
    return out
def calendar_metric(a,p):
    rows=[x for x in read(Q/'parts.csv')if x['host']==a.host and x['role']!='exclude']
    detail={};ok=True
    for role,g,e,c in [('discovery',.35,.23,2),('reserve',.37,.18,1)]:
        live=[x for x in rows if x['role']==role and(role!='discovery'or int(x['group'])in set(a.n))]
        info=sigwin(live,a.ctrl,np.array([p]))
        gap=info['gap'][0];w=info['eff'][0]
        ok&=bool(info['span']>=c*p and w>=e and gap<=g)
        detail.update({role+'_gap':gap,role+'_eff':w,role+'_nights':info['nights']})
    return dict(**detail,phase_pass=int(ok))
def controls(a,m):
    r=a.ctrl[0];j=m.names.index('c');b=m.beta[j:j+2];cov=m.cov[j:j+2,j:j+2]
    free=np.linalg.norm(b);err=np.sqrt(b@cov@b)/free;gain=b@np.linalg.solve(cov,b)
    pos,neg=[residual(a,v)for v in ('signed','invert')]
    assert abs(pos.beta[-1]+neg.beta[-1])<1.e-8
    z=pos.beta[-1]/pos.sig[-1]
    return dict(id=a.v,planet=r['pl_name'],period=r['pl_orbper'],expected=r['pl_rvamp'],amplitude=free,error=err,gain=gain,nominal=free/err,
        signed_amp=pos.beta[-1],signed_err=pos.sig[-1],signed_z=z,opposite_z=-z,pass3=int(z>=3.),free_pass3=int(free/err>=3.))
def scenarios(a):
    yield 'main',residual(a)
    for v in ['flat','quadratic','red','white','signed']:yield v,residual(a,v)
    for v in ['main','activity']:
        if v=='activity':
            if not a.act.size:continue
            yield v,residual(a,v)
        yield v+'_rotation',residual(a,v,ROT[a.v])
    if a.v in ('q01','q05'):yield 'alternate',residual(a,'alternate')
def indicator(a,f,p):
    for name,v in zip(DATA[a.v][2:],a.act.T):
        good=np.isfinite(v)
        if good.mean()<.9 or np.std(v[good])<=0:continue
        b=subset_data(a,good);b.y=(v[good]-v[good].mean())/v[good].std()
        b.err=np.ones(len(b.y));b.ctrl=[]
        m=residual(b,fixjit=0.);peak=response(b,m,f);orig=fixed(m,p)
        yield dict(id=a.v,field=name,n=len(b.t),corr=np.corrcoef(a.y[good],b.y)[0,1],P=peak['p'],fraction=peak['fraction'],at_primary=orig['gain']/(m.res@m.res))
def run():
    out=defaultdict(list)
    for r,rows,_ in registered(ALLOC):
        a=load(r,rows);f=period_grid(a.r,a)
        for label,m in scenarios(a):
            q=response(a,m,f)
            if label=='main':
                base=q['p'];ctrl=controls(a,m)
                out['recovery'].append(ctrl)
                print(a.host,'known-z',round(ctrl['nominal'],2),round(ctrl['signed_z'],2),'HZ p,K,m,gain',*[round(q[k],3)for k in ['p','amplitude','mass','gain']],flush=True)
                out['broad'].extend(broad(a,m))
                out['leave'].extend(stress(a,base))
                out['activity'].extend(indicator(a,f,base))
                b=SimpleNamespace(**vars(a));b.y=-a.y
                gg,u,v=scan(m,f);ng,nu,nv=scan(residual(b),f)
                err=max(abs(gg-ng).max(),abs(u+nu).max(),abs(v+nv).max())
                if err>=1.e-8:raise ValueError('sign inversion')
                out['signs'].append(dict(id=a.v,nfreq=len(f),max_abs_sign_error=err,peak=q['p'],opposite_peak=1./f[ng.argmax()]))
                out['precision'].append(dict(id=a.v,n=len(a.t),invalid=a.n_invalid,error=np.median(a.err),rms=np.std(a.y),n_nights=len(set(a.n)),span=m.span))
                out['nulls'].extend(null(a,m,f,q,label,8191))
                print('family',*[round(z['bonf3'],4)for z in out['nulls'][-3:]],flush=True)
            info=calendar_metric(a,q['p'])
            out['fits'].append(dict(id=a.v,host=a.host,model=label,n=m.n,nights=len(set(a.n)),span=m.span,jitter=m.jit,**q,**info,
                gain_at_main=fixed(m,base)['gain'],k_at_main=fixed(m,base)['k']))
    for name,rows in out.items():write(Q/(name+'.csv'),rows)
if __name__=='__main__':run()
