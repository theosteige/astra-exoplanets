"""Search public CHIRON orders for velocity-separated companions.

The linear score projects orthogonally to a library subspace of single stars,
a local RV, line depth and width terms in ~1500 km/s intervals. Tests are
reported in continuum light fractions. They do not cover equal-velocity
companions, sources outside the fiber, heavily broadened spectra or every
kind of spectral mismatch. No conversions to TESS bandpass or false-positive
probabilities are made.
"""
from tic425_chiron import *
from hip_spec_static import catalog,load_grid,hp,band_project,statsrows
from scipy.ndimage import maximum_filter1d
from scipy.signal import correlation_lags
from scipy.optimize import nnls
from functools import lru_cache
L=OUT/'lines';L.mkdir(exist_ok=True)
types=[3250,3700,4250,4850,5600,6100]
@lru_cache(None)
def lib():
    z,w,dv=catalog()
    bright=(z.logg>4.03)&(z.snr>55.)&(z.vsini.fillna(2.)<7.)
    z['use']='';z['bin']=np.nan
    for te,r in zip(types,[170.,175.,215.,175.,200.,240.]):
        d=((z.Teff-te)/r)**2+((z.feh+.05)/.4)**2
        j=z[(z.use=='')&bright&(abs(z.Teff-te)<=r)].index
        ix=d.loc[j].sort_values().index[:(8 if te==4850 else 13)]
        z.loc[ix,'bin']=int(te)
        z.loc[ix[::2],'use']='search'
        z.loc[ix[1::2],'use']='inj'
        assert len(ix)>5
    best=((z.Teff-4830.)/360.)**2+((z.logg-4.57)/.27)**2+((z.feh+.05)/.35)**2
    pool=best[(z.use=='')&bright&(abs(z.Teff-4830.)<560)].sort_values().index[:70]
    z.loc[pool[::2],'use']='basis';z.loc[pool[1::2],'use']='control'
    z.to_csv(L/'roles.csv',index=False)
    Y,K=load_grid()
    def combine(j):
        return Y[j].sum(0)/np.maximum(K[j].sum(0),1)
    basis=z[z.use=='basis'].index.to_numpy()
    avg=combine(basis)
    train=np.where(K[basis],Y[basis],avg)
    F=np.stack([combine(z[(z.use=='search')&(z.bin==te)].index)for te in types])
    return SimpleNamespace(z=z,w=w,dv=dv,f=Y,ok=K,basis=basis,avg=avg,train=train,templates=F)
def alignment(i,j):
    a=lib();v=order(i,j);bc=exposures()[i].logbc
    guess=24.9
    use=(v.w>5004.)&(v.w<6398.)&v.ok&~region(v.w,ATMOS+STELLAR)
    if use.sum()<500:return
    x=v.x[use]+bc
    y=v.f[use];y-=np.mean(y)
    f=CubicSpline(C*np.log(a.w),a.avg,extrapolate=False)
    def val(z):
        r=f(x-z)
        r-=np.mean(r)
        return (r@y)/np.linalg.norm(r)/np.linalg.norm(y)
    grid=np.arange(-110.,150.1,1.5)
    scores=np.array([val(z) for z in grid])
    at=grid[np.nanargmax(scores)]
    opt=minimize_scalar(lambda z:-val(z),bounds=(at-1.99,at+1.99),method='bounded')
    return dict(i=i,j=j,n=len(x),noise=mad(y),wave=v.w[use].mean(),vel=opt.x,corr=-opt.fun)
def align():
    t=pd.DataFrame([z for i in range(4) for j in range(9,37) if(z:=alignment(i,j))])
    t.to_csv(L/'align.csv',index=False)
    print(t.groupby('i')[['vel','corr','noise']].agg(['median','min','max']).round(4).to_string())
    return t
def spectrum(i,tab,smooth=1.8):
    a=lib();w=a.w
    x=C*np.log(w)
    # Center an entire exposure, avoiding per-order absorption of secondaries.
    z=tab[(tab.i==i)&(tab['corr']>.36)]
    vel=z.vel.median()
    b=exposures()[i].logbc
    y=np.zeros_like(w);sw=np.zeros_like(w)
    for j in z.j:
        q=order(i,j)
        wt=q.base**2/(q.base+25.)
        v=x+vel-b
        ok=q.ok&(abs(q.f)<1.25)&~region(q.w,ATMOS+STELLAR)
        good=np.interp(v,q.x,maximum_filter1d((~ok)*1.,13),left=1.,right=1.)<.001
        good&=(v>q.x[0]+25.)&(v<q.x[-1]-25.)
        if good.sum()<10:continue
        f=CubicSpline(q.x,gaussian_filter1d(q.f,smooth/np.median(np.diff(q.x))))(v[good])
        ww=np.interp(v[good],q.x,wt)
        y[good]+=f*ww;sw[good]+=ww
    ok=sw>.24*np.median(sw[sw>0.])
    # High-pass again with identical edge behavior for the aligned library.
    den=gaussian_filter1d(ok*1.,28./a.dv)
    out=np.divide(y,sw,out=np.zeros_like(y),where=ok)
    out-=gaussian_filter1d(out*ok,28./a.dv)/np.maximum(den,.01)
    ok&=den>.64
    return out,sw,ok
@lru_cache(None)
def series(smooth):
    t=pd.read_csv(L/'align.csv')
    v=[spectrum(i,t,smooth)for i in range(4)]
    y,w,ok=(np.array(g)for g in zip(*v))
    out=[]
    for k,take in [('early',[0,1,2]),('late',[3]),('combined',[0,1,2,3])]:
        mask=(ok[take].sum(0)>=min(len(take),2))
        wt=w[take]*ok[take]
        r=(y[take]*wt).sum(0)/np.maximum(1.,wt.sum(0))
        out.append((k,r,mask,wt.sum(0)))
    return out
def rank():
    a=lib()
    z=a.z
    # Similarity after broadening and line contrast scaling, allowing a free
    # global shift of ±1 grid element. Use for a coarse library check only.
    rec=[]
    for k,y,ok,w in series(1.15):
        ok&=a.ok[a.basis].mean(0)>.84
        for sig in (0.,1.,2.,3.,4.,5.,6.):
            f=a.f if sig==0 else gaussian_filter1d(a.f,sig/a.dv,axis=1)
            for sh in [-1,0,1]:
                for j,r in enumerate(f):
                    use=ok&np.roll(a.ok[j],sh)
                    if use.sum()<30000:continue
                    x=np.roll(r,sh)[use];b=y[use];wt=w[use]
                    c=(x*wt)@b;s=(x*wt)@x;q=(b*wt)@b
                    rec.append(dict(night=k,i=j,source=z.source_name[j],teff=z.Teff[j],mh=z.feh[j],logg=z.logg[j],
                       radius=z.radius[j] if 'radius'in z else np.nan,vsini=z.vsini[j],sig=sig,sh=sh,n=len(x),r=c/np.sqrt(s*q),
                       factor=c/s,scale=np.sqrt((q-c*c/s)/wt.sum()),rms=np.sqrt((q+s-2*c)/wt.sum())))
    df=pd.DataFrame(rec).sort_values('r',ascending=False).drop_duplicates(['night','i'])
    df.to_csv(L/'rank.csv',index=False)
    print(df.loc[df.night=='combined'].head(9).round(4).to_string(index=False))
if __name__=='__main__':
    if 'align' in sys.argv:align()
    if 'rank' in sys.argv:rank()
def orth_extra(x,m,npc=5):
    """Line-spread, continuum and broad-wing mismatch of both signs.

    Smooth nuisance basis only, common to all velocities and targets. A wide
    approximately symmetric halo at ±50 km/s in the initial score motivates
    this check. All original results retained, identical injections repeated.
    """
    mu=x.mean(0);g=np.gradient(mu);z=np.linspace(-1.,1.,len(mu))
    base=[np.ones_like(z),z,z*z,mu,g,np.gradient(g),mu*z,g*z]
    for w in [5.,10.,17.,28.,47.,78.]:
        r=gaussian_filter1d(mu,w,mode='reflect')
        base.extend([r,np.gradient(r)])
        if w in (10.,28.):base.append(z*r)
    Q=np.linalg.qr(np.stack(base,1)[m],mode='reduced')[0]
    tr=x[:,m]-(x[:,m]@Q)@Q.T
    vals,U=np.linalg.eigh(tr@tr.T)
    V=tr.T@U[:,-npc:]/np.sqrt(np.maximum(1.e-9,vals[-npc:]))
    return np.column_stack((Q,V))
def secondaries(npc=5,sig=2.6,broad=0.,smooth=1.15,extra=False):
    """Search for low rotational broadening, inject independent stellar templates.
    The empirical criterion for a recovery is a peak stronger than every peak
    in the original night AND all but 5 percent of noisy controls' maxima,
    recovered within 3 km/s of the injected velocity.
    """
    a=lib();w=a.w;n=len(w);dv=a.dv;z=a.z
    import hip_spec_static as hs
    if extra:hs.orth=orth_extra
    def filter_lib(x,s):
        if s>0:x=gaussian_filter1d(x,s/dv,axis=-1)
        return x-gaussian_filter1d(x,28./dv,axis=-1)
    pr=filter_lib(a.train,sig)
    temps=filter_lib(a.templates,1.15)
    reps=[];p=[];rng=np.random.default_rng(616419)
    ctrl=z[z.use=='control'].index
    for j in ctrl:
        x=np.where(a.ok[j],a.f[j],a.avg)
        sigj=rng.uniform(1.6,3.6)
        reps.append(filter_lib(x,sigj))
        p.append(dict(type='control',j=j,t0=z.Teff[j],bin=0,v=0.))
    # Injected stars are independent of the templates. No added shot noise.
    for t0 in types:
        for j in z.loc[(z.use=='inj')&(z.bin==t0)].index[:4]:
            x=filter_lib(a.f[j],np.hypot(1.15,broad))
            for sgn in [1.,-1.]:
                for v in sgn*np.r_[rng.uniform(4.,9.),rng.uniform(10.5,16.),rng.uniform(17.,25.),rng.uniform(25.,44.),rng.uniform(45.,69.),rng.uniform(70.,104.),rng.uniform(105.,145.)]:
                    reps.append(np.interp(np.arange(n)-v/dv,np.arange(n),x,left=0.,right=0.))
                    p.append(dict(type='inj',j=j,t0=z.Teff[j],bin=t0,v=v))
    p=pd.DataFrame(p);p['tag']=p.type;reps=np.array(reps)
    te=np.repeat(types,2*int(150/dv)+1)
    rows=[];peaks=[];curves=[]
    r0=np.random.default_rng(597623)
    for key,y,ok,wt in series(smooth)[:2]:
        live=ok&(a.ok[a.basis].mean(0)>.87)&(w>5000.)&(w<6396.)
        sp=np.array([y,*reps])
        # Empirical per-pixel noise scale, with the same smoothing as the data.
        # Only controls get additional noise.
        residual=y-np.median(pr,axis=0)
        scale=mad(residual[live]*np.sqrt(wt[live]))
        noise=gaussian_filter1d(r0.standard_normal((len(ctrl),n)),smooth/dv,axis=1)
        noise*=scale/np.maximum(1.,np.sqrt(wt))/np.std(noise)
        sp[1:1+len(ctrl)]+=noise
        print('projecting',key,'used pixels',sum(live),'controls',len(ctrl),flush=True)
        center,res,F,b,offset=band_project(w,dv,live,pr,temps,p,sp,npc=npc)
        v0=np.tile(offset,len(types))
        vmask=abs(v0)>=10.
        refs=slice(None,1+len(ctrl))
        for chosen,g in [('all',np.arange(len(F))),('red',np.where(center>=np.median(center))[0]),('blue',np.where(center<np.median(center))[0])]:
            beta,err=statsrows(F,b[:,refs],g)
            sc=beta/err
            m=np.nonzero(vmask)[0][sc[:,vmask].argmax(axis=1)]
            peak=np.max(sc[:,vmask],axis=1)
            threshold=max(peak[0],np.quantile(peak[1:],.95))
            for j,r in enumerate(m):
                peaks.append(dict(night=key,used=chosen,control=j,teff=te[r],v=v0[r],ampl=beta[j,r],err=err[j,r],z=peak[j],threshold=threshold))
            curves.append(pd.DataFrame(dict(night=key,used=chosen,teff=te,v=v0,ampl=beta[0],err=err[0],z=sc[0])))
            if chosen!='all':continue
            print(key,round(peak[0],3),te[m[0]],round(v0[m[0]],1),round(beta[0,m[0]],4),round(threshold,3),flush=True)
            for f in [.02,.03,.05,.06,.10,.15]:
                for inds in np.array_split(np.where(p.type=='inj')[0],18):
                    c=(1.-f)*b[:,:1]+f*b[:,inds+1]
                    bx,ux=statsrows(F,c,g)
                    x=bx/ux
                    pk=np.nonzero(vmask)[0][x[:,vmask].argmax(axis=1)]
                    for j,k in enumerate(inds):
                        r=p.iloc[k];im=pk[j]
                        q=np.argmin(abs(v0-r.v)+1.e3*(te!=r.bin))
                        rows.append(dict(**r.to_dict(),night=key,frac=f,est=bx[j,q],std=ux[j,q],z=x[j,q],
                          base=beta[0,q],matched=te[im],vfit=v0[im],peak=x[j,im],strength=bx[j,im],threshold=threshold,
                          recovered=bool(abs(v0[im]-r.v)<3. and x[j,im]>threshold)))
    tag=('wing_'if extra else '')+f'pc{npc}_s{sig}_b{broad}'
    pd.DataFrame(peaks).to_csv(L/(tag+'_peaks.csv'),index=False)
    pd.concat(curves).to_csv(L/(tag+'_curve.csv.gz'),index=False)
    df=pd.DataFrame(rows)
    df.to_csv(L/(tag+'_injections.csv.gz'),index=False)
    df['dv']=pd.cut(abs(df.v),[0.,10.,25.,70.,150.],labels=['near','small','medium','large'])
    stats=df.groupby(['night','frac','bin','dv'],observed=True).agg(count=('j','size'),recovered=('recovered','sum'),response=('est','median'))
    stats.to_csv(L/(tag+'_summary.csv'))
    print(df.query('abs(v)>=10').groupby(['night','frac','bin']).recovered.mean().unstack().round(2).to_string())
if __name__=='__main__':
    for x in sys.argv[1:]:
        if x.startswith(('test:','wing:')):
            _,npc,sig,broad=x.split(':')
            secondaries(int(npc),float(sig),float(broad),extra=x.startswith('wing:'))
