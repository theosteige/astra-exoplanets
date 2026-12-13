"""Alternative six-minute fluxes from TPF spatial weights, estimated using
out-of-transit data. Fit local event amplitudes and compare to shifted controls
with the same visibility pattern. Comparisons reuse time intervals, so counts
are descriptive and not a search-wide false-alarm probability.
"""
from multi_residual import *
from multi_peers import dates,EXTRA
from scipy.linalg import pinvh
from scipy.stats import norm
from time import monotonic
PS=U/'pixel_series';PS.mkdir(exist_ok=True)
METHODS=['prf','flat','gradient','diff','spoc','small','large','contam']
def wtfit(p,V,H):
    R=pinvh(V)
    L=R@H
    z=R@p-L@np.linalg.solve(H.T@L,L.T@p)
    return z/(z@p)
def flux(t,s):
    f=PS/f'{t}_{s}.parquet'
    if f.exists():return pd.read_parquet(f)
    m=cand(t)
    raw=data(t,s,'tp',True)
    if json.loads(ps.sub(t,s,'tp').with_suffix('.json').read_bytes())['stored']:
        r=ref(t,s,'tp')
    else:
        clean=raw.ok&(abs(delta(raw.t,m.period,m.epoch))>.90*m.days)&~block(t,raw.t,1.85)
        img=np.nanmedian(raw.f[clean].astype(float),axis=0)
        r=ps.fitref(t,s,'tp',img.reshape(raw.shape))
        r.empirical=(r.med-(r.model-r.star*r.f))/r.f
    x=raw.t
    ok=raw.ok&np.isfinite(raw.pos).all(1)
    oot=ok&(abs(delta(x,m.period,m.epoch))>.9*m.days)&~block(t,x,1.85)
    for tc in EXTRA.get((t,s),[]):oot&=abs(x-tc)>.9*m.days
    rad=np.hypot(r.x,r.y)
    valid=np.isfinite(raw.f+raw.e)&(raw.e>0)
    mask=(rad<4.35)&r.good&(valid[ok].mean(0)>.995)
    ok&=valid[:,mask].all(1)
    oot&=ok
    if oot.sum()<200:raise ValueError((t,s,oot.sum()))
    F=raw.f[:,mask].astype('d');sig=raw.e[:,mask].astype('d')
    F-=np.median(F[oot],axis=0)
    sky=np.c_[np.ones(mask.sum()),r.x[mask],r.y[mask]]
    h=r.empirical[mask];pr=r.star[mask]
    p0=np.nanmedian(sig[oot]**2,axis=0)
    base=np.c_[np.ones(len(x)),x-np.median(x),raw.sky-np.median(raw.sky[oot]),raw.pos]
    K=np.linalg.lstsq(base[oot],F[oot],rcond=1e-8)[0]
    a=F-base@K
    good=oot&(np.mean(a**2/p0,axis=1)<np.percentile(np.mean(a[oot]**2/p0,axis=1),96.5))
    b=np.diff(F,axis=0)[good[1:]&good[:-1]&(np.diff(x)<1.5*raw.dt)]
    D=np.diag(p0)
    V=.67*np.cov(a[good].T)+.33*D
    w=wtfit(h,V,sky)
    wx=wtfit(h,D,sky)
    wg=wtfit(h,V,np.c_[sky,K[-2:].T/np.linalg.norm(K[-2:].T,axis=0)])
    wd=wtfit(h,.39*np.cov(b.T)+.22*D,sky)
    with np.load(CONTROL/f'{t}_{s}.npz')as q:ap=(q['mask'].ravel()[mask]&2)>0
    vs=[z.astype(float)/(z@h)for z in [ap,rad[mask]<1.48,rad[mask]<2.2]]
    # Suppress the brightest close neighbor. For A,B explicitly use the
    # potentially unresolved western/southern source.
    cat=ps.coords(t,s,'tp')
    if t==A:row=cat[cat.ID=='937589307'].iloc[0]
    elif t==B:row=cat[cat.id=='2355423016463235072'].iloc[0]
    elif t==J:row=cat[cat.ID=='356158566'].iloc[0]
    else:row=cat.iloc[1]
    p=r.fn(r.x[mask]-(row.x0-cat.x0.iat[0]),r.y[mask]-(row.y0-cat.y0.iat[0]))
    wc=wtfit(h,V,np.c_[sky,p])
    weights=np.stack([w,wx,wg,wd,*vs,wc]).T
    assert np.allclose(h@weights,1.,atol=1e-6)
    scale=weights*(1.e6/r.f)
    y=F@scale;err=np.sqrt(sig**2@scale**2)
    dct=dict(time=x,pc1=raw.pos[:,0],pc2=raw.pos[:,1],sky=raw.sky,ok=ok,cal=good)
    for i,k in enumerate(METHODS):dct[k]=y[:,i];dct['err_'+k]=err[:,i]
    o=pd.DataFrame(dct)
    o.to_parquet(f,index=False)
    np.savez_compressed(PS/f'{t}_{s}_weights.npz',mask=mask,q=h,w=weights,p=p,neighbor=row.id,leak=p@weights,response=pr@weights,dx=K[-2:].copy(),flux=r.f)
    return o
@lru_cache(32)
def get(t,s):
    z=flux(t,s)
    ok=z.ok.to_numpy()&np.isfinite(z[METHODS].to_numpy()).all(1)
    u=z[ok]
    x=u.time.to_numpy();y=u[METHODS].to_numpy()
    # Clip entire obvious offset frames. Keep moderate low values and flares.
    er=u[['err_'+k for k in METHODS]].to_numpy()
    return SimpleNamespace(t=x,y=y,err=er,pos=u[['pc1','pc2']].to_numpy(),sky=u.sky.to_numpy(),dt=np.median(np.diff(x)),t0=t,s=s)
def single(v,m,tc,match=None,mode='motion',cut=False,inj=0.,width=3.0):
    x=v.t-tc;dt=v.dt
    ok=abs(x)<np.clip(width*m.days,.36,.91)
    if match is not None:
        ok&=abs(delta(v.t,m.period,m.epoch))>.71*m.days
        h=np.searchsorted(match.x,x).clip(1,len(match.x)-1)
        ok&=np.minimum(abs(x-match.x[h]),abs(x-match.x[h-1]))<.76*dt
    if cut:ok&=~block(v.t0,v.t,1.65)
    i=np.flatnonzero(ok)
    if len(i)<16:return
    i=min(np.split(i,np.flatnonzero(np.diff(x[i])>max(.16,.95*m.days))+1),key=lambda z:min(abs(x[z])))
    if len(i)<16:return
    r=x[i]
    if sum(abs(r)<.5*m.days)<max(3,.2*m.days/dt)or sum(abs(r)>.66*m.days)<8:return
    g=template(m,r,dt)
    if match is not None and (sum(g)<.78*sum(match.g)or len(r)<.75*len(match.x)):return
    X=basis(r,degree=2 if 'quad'in mode else 1)
    if mode!='plain':
        D=v.pos[i];X=np.c_[X,D-D.mean(0)]
    if 'sky'in mode:X=np.c_[X,v.sky[i]-np.mean(v.sky[i])]
    if not cut:
        for k in others_k(v.t0):
            z=template(k,delta(v.t[i],k.period,k.epoch),dt)
            if sum(z>.05)>=2:X=np.c_[X,z]
    H=np.c_[X,-g]
    pinv=np.linalg.pinv(H,rcond=1.e-9)
    d=pinv[-1]
    if np.linalg.norm(d)>.80 or abs(d@g+1.)>1.e-3:return
    y=v.y[i]-inj*g[:,None]
    dep=d@y
    ph=np.sqrt(d**2@(v.err[i]**2))
    u=y-H@(pinv@y)
    std=np.std(u,axis=0)
    j=np.floor(r*24.*2).astype(int)
    G=np.zeros((np.ptp(j)+1,len(dep)));np.add.at(G,j-j.min(),d[:,None]*u)
    scale=np.maximum.reduce([ph,np.sqrt((d@d)*(std**2)),np.linalg.norm(G,axis=0)])
    return SimpleNamespace(x=r,g=g,X=X,y=y,err=v.err[i],depth=dep,noise=scale,white=ph,norm=np.linalg.norm(d),left=sum(r<-.68*m.days),right=sum(r>.68*m.days))
def run(t,mode='motion',cut=False,n=240):
    m=cand(t);outputs=[];shifts=[]
    for s in star(t).secs:
        v=get(t,s)
        for tc in dates(t,s):
            obs=single(v,m,tc,mode=mode,cut=cut)
            if obs is None:continue
            is_event=abs(delta(tc,m.period,m.epoch))<.25*m.days
            j=int(round((tc-m.epoch)/m.period))
            info=dict(tic=t,s=s,tc=tc,cy=j,mode=mode,cut=cut,event=is_event)
            res=[]
            # All control shifts are within the same sector. Identical envelope
            # and masks, with small differences allowed for missing cadences.
            for e in np.linspace(v.t.min()-obs.x.min(),v.t.max()-obs.x.max(),n+2)[1:-1]:
                z=single(v,m,e,obs,mode,cut)
                if z is None or not .60<z.norm/obs.norm<1.75:continue
                dep=z.depth*obs.norm/z.norm
                res.append(dep);shifts.append(dict(**info,mid=e,**dict(zip(METHODS,dep))))
            if not res:continue
            a=np.asarray(res)
            for l,k in enumerate(METHODS):
                y=a[:,l];d=obs.depth[l]
                q=fixed(obs.x,obs.y[:,l],obs.X,obs.err[:,l],obs.g,m.depth)
                outputs.append(dict(**info,ap=k,npts=len(obs.x),inside=sum(obs.g>.01),left=obs.left,right=obs.right,
                      fixed=d,sig=obs.noise[l],ph=obs.white[l],n=len(y),mu=y.mean(),med=np.median(y),rms=np.std(y),mad=robust(y),
                      zmean=(d-y.mean())/np.std(y),zmed=(d-np.median(y))/robust(y),ngt=sum(y>=d),nlt=sum(y<=d),**q))
            print(t,s,round(tc,3),mode,cut,len(res),int(obs.depth[0]),round((obs.depth[0]-a[:,0].mean())/np.std(a[:,0]),2),flush=True)
    path=f'{t}_{mode}_{int(cut)}'
    pd.DataFrame(outputs).to_csv(PS/(path+'_events.csv'),index=False)
    pd.DataFrame(shifts).to_parquet(PS/(path+'_controls.parquet'),index=False)
if __name__=='__main__':
    for t in map(int,sys.argv[1:]):
        for s in star(t).secs:flux(t,s)
    for mode,cut in [('motion',False),('sky',False),('motion',True),('quadsky',False),('plain',False)]:
        for t in map(int,sys.argv[1:]):run(t,mode,cut)

