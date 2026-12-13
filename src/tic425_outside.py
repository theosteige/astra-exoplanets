"""Two separate attempts to falsify each photometric stellar alternative.

Predict companion eclipses outside the fitted windows using only the same
sectors. TESS coverage is evaluated for the actual shape and conjunction time.
Evaluate Gaia epoch radial velocities, including a worst case where spectra
are completely blended and the returned velocity is a flux weighted average.
Post-fit diagnostics. Never multiply these by a validation probability.
"""
from tic425_eclipses import *
def known(t):return models()[1:]
def cand(t):return body(0)
from tic197_aux import sample,odds
from tic197_gaia import amplitude,kepler
from hip_eb_predict import planned
from scipy.stats import chi2
OUTX=EC/'companion';OUTX.mkdir(exist_ok=True)
@lru_cache(128)
def curves(t,s,mode='pdc'):
    v=lc(t,s,mode)
    q=cand(t)
    mask=v.ok & (abs(delta(v.t,q.period,q.epoch)) > (min(.99,max(.25,3*q.days))+.008))
    for body in known(t):mask &= (abs(delta(v.t,body.period,body.epoch))>body.days*.9)
    tm=v.t[mask]
    if len(tm)<50:return None
    y=v.y[mask];e=v.e[mask]
    scale=1e6/(np.median(y)*v.fac)
    y=(y-np.median(y))*scale
    e=e*scale
    wt=robust(np.diff(y)[np.diff(tm)<1.5*v.dt])/np.sqrt(2.)
    ratio=wt/np.median(e)
    e*=ratio if not .02<ratio<50. else max(.80,ratio)
    bw=4 if v.dt<.002 else 1
    if bw>1:
        g=np.floor((tm-tm[0])/(bw*v.dt)+.0001).astype('i8')
        w=e**-2
        tw=np.bincount(g,weights=w);ii=np.bincount(g)>=bw*.70
        avg=lambda x:np.bincount(g,weights=x*w)[ii]/tw[ii]
        tm,y,e=avg(tm),avg(y),1./np.sqrt(tw[ii])
    return tm,y,e,v.dt*bw
def predict(r,t,mode='pdc',ns=5):
    z=planned(r)
    out=dict(idx=r.idx,visible=z is not None,phase=.5+r.dt/r.P,
       legal=min(r.u2,r.u2+2.*r.v2,1.-r.u2-r.v2)>=0.,depth=0.,duration=0.,n=0,
       nsec=0,full=0,cov=0.,gain=0.,low=0.,high=0.,worst=np.nan,missing=0)
    if z is None or not out['legal']:return out
    p,tc,t1,t4,depth,mod=z;dur=t4-t1
    out.update(depth=depth,duration=24.*dur)
    span=min(2.2,max(.28,dur*2.85))
    for s in sorted(star(t).secs+star(t).full):
        data=curves(t,s,mode)
        if data is None:continue
        x,y,e,dt=data
        for h in range(int(np.ceil((x[0]-tc-t4)/p)),int(np.floor((x[-1]-tc-t1)/p))+1):
            tbar=tc+h*p
            i,j=np.searchsorted(x,[tbar-span,tbar+span]);ids=np.arange(i,j)
            for jj in np.split(ids,np.flatnonzero(np.diff(x[ids])>.16)+1):
                if len(jj)<12:continue
                tmp=x[jj]-tbar
                inside=(tmp>t1)&(tmp<t4);n=inside.sum()
                if n<3 or sum(~inside)<9:continue
                dx=(tmp[:,None]+dt*((np.arange(ns)+.5)/ns-.5)).ravel()
                model=mod(dx).reshape(-1,ns).mean(1)
                if s in star(t).full:model*=.82
                gain=odds(x[jj],y[jj],e[jj],model)
                if gain<out['low']:out.update(low=gain,worst=tbar,missing=s)
                out['gain']+=gain;out['high']=max(out['high'],gain)
                out['n']+=int(n);out['nsec']+=1
                out['full']+=int((tmp<t1).sum()>=6 and (tmp>t4).sum()>=6)
                out['cov']=max(out['cov'],n*dt/dur)
    return out
def vels(d,tic,branch,sig=1.,clean=False):
    v=pd.read_csv(R/f'bright/external/rv_gaia_{tic}.csv')
    v=v[v.valid&np.isfinite(v.bjd_tdb+v.rv+v.rv_error)&(v.rv_error>0)]
    if clean:v=v[v.outlier_status==0]
    t,y,r=v.bjd_tdb.values-2457000.,v.rv.values,v.rv_error.values
    y=y-np.mean(y)
    flip=branch.startswith(('occult','flip'))
    mult=2 if branch.startswith(('pair','flip')) else 1
    p=mult*d.P.values
    ecc=d.e.values;w=d.w.values
    ph=kepler(t,p[:,None],d.epoch.values[:,None],ecc[:,None],w[:,None])
    cosi=(d.b/d.a).values*(1.+ecc*np.sin(w))/(1.-ecc**2)
    sini=np.sqrt(1.-cosi*cosi)
    k=amplitude(p,d.m1.values,d.m2.values,ecc,sini)
    model=ph*k[:,None]*(-1 if flip else 1)
    frac=d.f.values if not flip else 1.-d.f.values
    reduced=frac-(1.-frac)*d.m1.values/d.m2.values
    def ratio(Y):
        Y=np.atleast_2d(Y)
        l=[]
        for jit in ([0.] if sig==0. else np.arange(0.,12.001,.25)):
            v=r*r+jit*jit
            a=1./v
            c=(-.5*(np.log(v).sum()+np.log(a.sum()))-
               (.5*(jit/sig)**2 if sig else 0.)-
               (np.log(2.) if sig and jit in (0.,12.) else 0.))
            q=np.sum(Y*Y*a[None,:],axis=1)-(Y@a)**2/a.sum()
            l.append(c-.5*q)
        return logsumexp(l,axis=0)
    nul=ratio(y)
    # The two nights of CHIRON have an arbitrary common zero point.
    # Compare the 2023-2021 difference. Floors include possible drift.
    tc=pd.read_csv(HOME/'chiron/epochs.csv').btjd.values
    chl=kepler(tc,p[:,None],d.epoch.values[:,None],ecc[:,None],w[:,None])*k[:,None]*(-1 if flip else 1)
    diff=chl[:,-1]-np.mean(chl[:,:3],axis=1)
    dv=np.max(abs(chl)*(1.+(d.m1/d.m2).values[:,None]),axis=1)
    pos=(np.min(frac.values[:,None] if hasattr(frac,'values')else frac[:,None],axis=1))
    db=diff*reduced
    return dict(K=k,Kblend=k*reduced,primary=ratio(y[None,:]-model)-nul,blend=ratio(y[None,:]-model*reduced[:,None])-nul,n=len(t),diff=diff,delta_blend=db,split=dv,second=np.minimum(pos,1-pos))
def mlog(x):return logsumexp(x)-np.log(len(x))
def qnt(q,w):
    val=np.array(q);j=np.argsort(val);c=np.cumsum(w[j])-.5*w[j]
    return np.interp([.05,.16,.50,.84,.95],c,val[j])
def row(f,mode='pdc',n=1536,seed=159357):
    m=json.loads(f.read_text());t=m['tic'];b=m['branch']
    info={k:m[k]for k in 'tic sample mult place branch logZ err seed file'.split()}
    info['outside']=mode
    p=pd.read_parquet(f.with_suffix('.parquet'))
    weights=softmax(p.logwt.to_numpy())
    for name in 'a b k rp light m1 m2 e pr'.split():
        if name not in p:continue
        for nm,x in zip(['05','16','50','84','95'],qnt(p[name],weights)):info[name+nm]=x
    if m['place']=='target':return info,[]
    d=sample(f,seed,n)
    if b.startswith(('pair','flip')):
        u=pd.DataFrame(dict(idx=d.idx.values,legal=True,n=0,full=0,gain=0.,depth=np.nan,visible=True))
    else:
        path=OUTX/f'{f.stem}_{mode}_{n}_{seed}.parquet'
        if not path.exists():
            tic=time.monotonic()
            u=pd.DataFrame([predict(r,t,mode) for r in d.drop_duplicates('idx').itertuples()])
            assert np.isfinite(u.gain.values).all()
            u.to_parquet(path,index=False)
            print(path.name,len(u),round(time.monotonic()-tic,1),flush=True)
        u=pd.read_parquet(path).set_index('idx').loc[d.idx].reset_index()
    assert np.array_equal(u.idx,d.idx)
    good=u.legal.values;d=d[good];u=u[good]
    v=u.gain.to_numpy();w=softmax(v)
    info.update(n=n,legal=len(u),vis=int(u.visible.sum()),seen=int(sum(u.n>0)),full=int(sum(u.full>0)),absent=int(sum(v< -5.)),positive=int(sum(v>5.)),
        depth=np.median(u.depth),low=np.min(v),gain50=np.median(v),high=np.max(v),lmean=mlog(v),lclip=mlog(np.minimum(0.,v)),eff=1./(w@w),
        faint=w@(d.light.values<.002),outside_light=qnt(d.light,w)[2])
    rv=[]
    if m['place']=='direct':
        for sig,clean in [(0.,False),(1.,False),(3.,False),(1.,True)]:
            z=vels(d,t,b,sig,clean)
            for kind in ['primary','blend']:
                k=z['K' if kind=='primary' else 'Kblend'];ll=z[kind]
                shift=z['diff' if kind=='primary'else 'delta_blend']
                ch={f'diff{a}':np.quantile(shift,a/100.)for a in [5,50,95]}
                for floor in [.1,.3,1.]:
                    score=-.5*(shift**2-2.*.014*shift)/(floor*floor)
                    ch['chi'+str(floor)]=mlog(score)
                    ch['joint_chi'+str(floor)]=mlog(score+ll+v)
                ch['obvious_two']=np.mean((z['split']>18.)&(z['second']>.15))
                rv.append(dict(**info,**ch,sig=sig,clean=clean,kind=kind,nrv=z['n'],K05=np.quantile(k,.05),K50=np.median(k),K95=np.quantile(k,.95),
                    favored=int(sum(ll> -5.)),rv50=np.median(ll),rvbest=ll.max(),rvmean=mlog(ll),jointbest=(ll+v).max(),joint=mlog(ll+v)))
    return info,rv
def overview(tic,mode='pdc',n=1536):
    rows=[];vs=[]
    for f in sorted(EC.glob(f'{tic}_*.json')):
        s,r=row(f,mode,n);rows.append(s);vs+=r
    df=pd.DataFrame(rows)
    if not len(df):return
    df.to_csv(EC/f'cmp_{tic}_{mode}.csv',index=False)
    pd.DataFrame(vs).to_csv(EC/f'rv_{tic}_{mode}.csv',index=False)
    print(df.reindex(columns='tic mult sample place branch logZ err rp50 light50 seen absent lmean eff'.split()).round(3).to_string(index=False))
    return df,pd.DataFrame(vs)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        a=arg.split(':')
        overview(dict(T=T)[a[0]],a[1] if len(a)>1 else 'pdc',int(a[2]) if len(a)>2 else 1536)
