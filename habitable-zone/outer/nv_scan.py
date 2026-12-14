"""GLS screen, activity and phase checks, leave-night sensitivity and cadence-preserving nulls."""
from nv_model import *
from scipy.signal import find_peaks
from scipy.stats import chi2
ROT={'v00':40.8,'v02':77.6}
def period_grid(r,a):
    low=1./num(r['pout']);high=1./num(r['pin'])
    f=np.linspace(low,high,1+max(256,int(np.ceil((high-low)*np.ptp(a.t)*28.))))
    return f
def response(a,m,f):
    z,b,c=scan(m,f);j=int(z.argmax());p=1./f[j]
    amp=np.hypot(b[j],c[j]);mass=amp/K(1.,p,num(a.r['mass']))
    return dict(p=p,gain=z[j],amplitude=amp,mass=mass,phase=np.arctan2(c[j],b[j]),fraction=z[j]/(m.res@m.res),a=b[j],b=c[j])
def calendar_metric(a,p):
    e=[x for x in read(D/'parts.csv')if x['id']==a.v and x['role']!='exclude']
    out={};valid=True
    for role,egap,emin,cycles in [('discovery',.35,.23,2),('reserve',.37,.18,1)]:
        b=[x for x in e if x['role']==role];t=np.array([float(x['time_jd'])for x in b])
        keep=mask_transit(t,a.ctrl)
        if role=='discovery':keep&=np.isin([int(x['group'])for x in b],a.n)
        pick=[x for x,k in zip(b,keep)if k]
        z=sigwin(pick,a.r,np.array([p]));gap=z['gap'][0];eff=z['eff'][0]
        good=gap<=egap and eff>=emin and z['span']>=p*cycles
        valid&=bool(good);out.update({role+'_gap':gap,role+'_eff':eff,role+'_nights':z['nights']})
    return dict(**out,phase_pass=int(valid))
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
def scenarios(a):
    yield 'main',a,residual(a)
    for v in ['flat','ecc','free','red','white']:
        yield v,a,residual(a,v)
    s=subset_data(a,a.ok)
    yield 'off_transit',s,residual(s)
    if a.act.size:
        yield 'activity',a,residual(a,'activity')
    for rot in ([ROT[a.v]]if a.v in ROT else [])+([68.]if a.v=='v02'else []):
        for v in ['main','activity']:
            yield v+'_P'+str(rot),a,residual(a,v,rot)
    if a.v=='v02':
        for j in [-.006,.006]:
            z=SimpleNamespace(**vars(a));z.t=a.t+j
            yield 'JD_shift_'+str(j),z,residual(z)
def predictors(a,m,variant):
    preds=[]
    for r in a.ctrl:
        p=r['pl_name'];j=m.names.index(p);b=m.beta[j];s=m.sig[j]
        preds.append(dict(id=a.v,host=a.host,planet=p,model=variant,P=r['pl_orbper'],expected=r['pl_rvamp'],amp=b,error=s,
                       signed_z=b/s,opposite_z=max(0.,-b/s),pass3=int(b/s>=3.)))
    return preds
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
    rng=np.random.default_rng(13371+int(a.v[1:]))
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
            null95=np.quantile(maxima,.95),null99=np.quantile(maxima,.99),hits=hits,p=prob,primary_bonf4=min(1.,4*prob)if variant=='main'else ''))
    return out
def diagnostics(a,f):
    out=[]
    for j in range(a.act.shape[1]):
        z=a.act[:,j];keep=np.isfinite(z)
        if keep.mean()<.9 or not np.std(z[keep])>0:continue
        q=subset_data(a,keep);q.y=(z[keep]-np.mean(z[keep]))/np.std(z[keep]);q.ctrl=[];q.err=np.ones(len(q.t))
        m=residual(q,fixjit=0.);y=response(q,m,f)
        out.append(dict(id=a.v,field='Theta'+str(j)if a.v=='v00'else ('dlW','dtemp')[j],p=y['p'],gain=y['gain'],fraction=y['fraction']))
    return out
def run():
    variants=[];peaks=[];tests=[];controls=[];leave=[];act=[];signs=[];raw=[]
    for r,rows,_ in registered(ALLOC):
        a=load(r,rows);f=period_grid(r,a)
        for variant,s,m in scenarios(a):
            q=response(s,m,f);info=calendar_metric(s,q['p'])
            variants.append(dict(id=a.v,host=a.host,model=variant,n=m.n,nights=len(np.unique(s.n)),span=m.span,jitter=m.jit,**q,**info))
            controls.extend(predictors(s,m,variant))
            if variant=='main':
                print(a.v,'P, K, mass, gain',*(round(q[k],4)for k in ['p','amplitude','mass','gain']),info['phase_pass'],flush=True)
                peaks.extend(broad(a,m));leave.extend(stress(a,q['p']));act.extend(diagnostics(a,f))
                z=SimpleNamespace(**vars(a));z.y=-a.y
                alt=residual(z);gg,bb,cc=scan(m,f);gn,bn,cn=scan(alt,f)
                err=max(abs(gg-gn).max(),abs(bb+bn).max(),abs(cc+cn).max())
                if err>1e-8:raise ValueError('sign symmetry')
                signs.append(dict(id=a.v,nfreq=len(f),max_abs_sign_error=err,peak=q['p'],opposite_peak=1/f[gn.argmax()]))
                raw.append(dict(id=a.v,invalid=a.n_invalid,transit_mask=int((~a.ok).sum()),err=np.median(a.err),rms=np.std(a.y),n_nights=len(set(a.n)),mean_span=m.span))
            if variant=='main'or variant=='red'or variant.startswith('main_P'):
                tests.extend(null(s,m,f,q,variant,8191))
    for name,items in [('fits',variants),('broad',peaks),('nulls',tests),('recovery',controls),('leave',leave),('activity',act),('signs',signs),('precision',raw)]:write(D/(name+'.csv'),items)
if __name__=='__main__':run()
