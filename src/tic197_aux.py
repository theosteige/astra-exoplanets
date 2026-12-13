"""Single stream per sector for out-of-transit checks on WT 813.

PDC for sectors 1/105/106 and rectangular full-frame cutouts elsewhere.
Fixed PRF extraction with an affine sky null and increment covariance trained
with clipped outlier epochs. Discard the fitted windows before testing any
prediction. Only one reduction at a time.
"""
from tic197_fit import *
from hip_eb_predict import planned
from hip_visit_kernel import kernel,dbl
from scipy.special import logsumexp,softmax
from hip_auxlikelihood import grid
from types import SimpleNamespace
AUX=OUT/'aux';AUX.mkdir(exist_ok=True)
def ffiseries(s):
    dest=AUX/f'ffi{s}.npz'
    if not dest.is_file():
        k='ffi';a=data(s);tc=T0+PR*ALL[s]
        seed=(a.d['QUALITY']==0)&np.isfinite(a.t)&(abs(a.t-tc)>.7)
        if s in [28,95]:r=ref0(s)
        else:
            img=np.median(a.d['FLUX'][seed],axis=0).astype(float)
            r=scene(s,img,k)
        t=a.t[seed];F=a.d['FLUX'][seed].astype(float).reshape(len(t),-1)
        unc=a.d['FLUX_ERR'][seed].astype(float).reshape(len(t),-1)
        h=np.hypot(r.x,r.y)<4.30;F=F[:,h];unc=unc[:,h]
        valid=np.isfinite(F+unc).all(1)&(np.min(unc,axis=1)>0.)&(F.max(1)>100.)
        t=t[valid];F=F[valid];unc=unc[valid]
        q=r.prfs[0,h]+r.resid[h]/r.fm[:2].sum()
        b=r.prfs[1,h]+r.resid[h]/r.fm[:2].sum()
        diag=np.median(unc**2,axis=0)
        delta=np.diff(F,axis=0);v=np.sqrt(np.mean(delta**2/diag,axis=1))
        C=np.cov(delta[(v<np.quantile(v,.975))&(np.diff(t)<1.1*a.exp)].T)*.5
        W=pinvh(.9*C+.1*np.diag(diag))
        sky=np.c_[np.full(h.sum(),1.),r.x[h],r.y[h]]
        W-=W@sky@np.linalg.solve(sky.T@W@sky,sky.T@W)
        u=W@q;u/=u@q
        y=(F@u)/r.fm[0]*1.e6
        e=np.sqrt((unc**2)@(u**2))/r.fm[0]*1.e6
        # Excise no points with reference to the sign of a possible eclipse.
        # Keep the errors large for poor pointing or high sky.
        y-=np.median(y)
        m=robust(np.diff(y))/np.sqrt(2.)/np.median(e)
        e*=np.clip(m,.87,2.)
        fr=(u@b)*r.fm[1]/r.fm[0]
        np.savez_compressed(dest,t=t,y=y,unc=e,exp=a.exp,ratio=fr,w=u,h=h,ptrend=m)
        print('extracted',s,len(y),'ratio B',round(fr,3),'observed/nominal',round(m,3),'sd',round(robust(y),2),'width',round(a.exp*86400),flush=True)
    with np.load(dest) as f:
        return f['t'],f['y'],f['unc'],float(f['exp']),float(f['ratio'])
@lru_cache(32)
def curve(s,kind='images'):
    if s not in CYC and kind=='images':return ffiseries(s)
    if s in CYC:
        ap='sap'if kind=='sap'else 'pdc'
        t,y,e,exp,ratio,_=lc(s,ap)
    else:
        ap='qlpfull' if kind=='filtered' else 'qlpsap'
        if ap=='qlpfull':
            t,y,e,exp,_=lc(s,ap)[:5]
        else:
            z=qlp(TIC,s);t=z['TIME'];F=z['SAP_FLUX']
            ok=np.isfinite(t+F)&(F>0)&(z['QUALITY']==0)
            t=t[ok];y=(F[ok]/np.median(F[ok])-1.)*1.e6
            e=np.full_like(y,robust(np.diff(y))/np.sqrt(2.))
            exp=1./(144. if s==28 else 432.)
        ratio=.4285
    i=abs(t-T0-PR*ALL[s])>.7
    return t[i],y[i],e[i],exp,ratio
def odds(t,y,e,loss):
    a=dbl(np.diff(t,prepend=t[0]));x=dbl(t-np.mean(t));end=np.array([len(t)],dtype='i4')
    var=dbl(e*e);mult=np.ones(1,'d')
    cv=kernel().whiten
    def like(v):
        y=dbl(v)
        args=[1,end.ctypes.data,a.ctypes.data,y.ctypes.data,x.ctypes.data,var.ctypes.data,mult.ctypes.data]
        return np.array([cv(*args,r*r,3.**.5/rho,0.) for r,rho in grid()])
    ll=like(y);lt=like(y+loss)
    return logsumexp(lt)-logsumexp(ll)
def predict(r,kind='images',ns=5):
    # Interface with hip_eb_predict.planned for the opposite eclipse:
    # uses a/R of the other star, reversed limb darkening and periastron.
    z=planned(r)
    out=dict(run=r.run,idx=r.idx,visible=z is not None,phase=.5+r.dt/r.P,
       legal=min(r.u2,r.u2+2.*r.v2,1.-r.u2-r.v2)>=0.,depth=0.,duration=0.,n=0,
       nsec=0,full=0,cov=0.,gain=0.,low=0.,high=0.,worst=np.nan,missing=0)
    if z is None or not out['legal']:return out
    p,tc,t1,t4,depth,mod=z;dur=t4-t1
    out.update(depth=depth,duration=24.*dur)
    span=min(3.,max(.36,dur*2.85))
    for s in ALL:
        t,y,e,expl,ratio=curve(s,kind)
        for h in range(int(np.ceil((t[0]-tc-t4)/p)),int(np.floor((t[-1]-tc-t1)/p))+1):
            tbar=tc+h*p
            i,j=np.searchsorted(t,[tbar-span,tbar+span]);ids=np.arange(i,j)
            for jj in np.split(ids,np.flatnonzero(np.diff(t[ids])>.16)+1):
                if len(jj)<15:continue
                x=t[jj]-tbar
                inside=(x>t1)&(x<t4);n=inside.sum()
                if n<3 or sum(~inside)<10:continue
                dx=(x[:,None]+expl*((np.arange(ns)+.5)/ns-.5)).ravel()
                model=mod(dx).reshape(-1,ns).mean(1)
                if r.place=='directB':model*=ratio
                # More conservative than assuming a full crowding correction
                if kind!='images' and s not in CYC:model*=.68
                gain=odds(t[jj],y[jj],e[jj],model)
                if gain<out['low']:out.update(low=gain,worst=tbar,missing=s)
                out['gain']+=gain;out['high']=max(out['high'],gain)
                out['n']+=int(n);out['nsec']+=1
                out['full']+=int((x<t1).sum()>=6 and (x>t4).sum()>=6)
                out['cov']=max(out['cov'],n*expl/dur)
    return out
def sample(path,seed,n):
    j=json.loads(path.read_text());d=pd.read_parquet(path.with_suffix('.parquet'))
    r=np.random.default_rng(seed)
    d=d.assign(idx=d.index,place=j['place'],run=j['seed']).iloc[r.permutation(len(d))]
    u=(np.arange(n)+r.random())/n
    return d.iloc[np.searchsorted(np.cumsum(softmax(d.logwt.to_numpy())),u)]
def run(f,nsamp=1536,kind='images',nsub=5):
    dest=AUX/f'{f.stem}_{kind}_{nsamp}_{nsub}.parquet'
    if dest.exists() and np.all(np.isfinite(pd.read_parquet(dest,columns=['gain']).gain)):return
    a=sample(f,8312007,nsamp);rows=[];tic=time.monotonic()
    for i,r in enumerate(a.itertuples()):
        rows.append(predict(r,kind,nsub))
        if i%256==255:print(f.stem,kind,i+1,round(time.monotonic()-tic,2),flush=True)
    df=pd.DataFrame(rows)
    assert np.isfinite(df.gain).all()
    df.to_parquet(dest,index=False)
    print('done',dest.name,'seen',sum(df.n>0),'full',sum(df.full>0),'gain<-5',sum(df.gain< -5.),'gain>5',sum(df.gain>5.),'median depth',round(df.depth.median()),flush=True)
if __name__=='__main__':
    args=sys.argv[1:]
    for s in [28,68,95]:ffiseries(s)
    for arg in args:
        kind,n,x,match=arg.split(':')
        for f in sorted((OUT/'eclipses').glob(match+'.json')):
            if json.loads(f.read_text())['branch'].startswith(('pair','flip')):continue
            run(f,int(n),kind,int(x))
