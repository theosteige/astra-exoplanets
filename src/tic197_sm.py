"""SkyMapper DR4 short-exposure sensitivity and chromatic astrometry.

Fit sky, both stars with independent centers and intensities, shared elliptical
Moffat core plus Gaussian wings. A first-order projection measures the response
to a trial third source. Compare sky-fixed and co-moving sources. Empirical
scatter vs angle makes the reference limit conservative but is NOT 5-sigma
coverage or a speckle observation. Test finite-amplitude nonlinear recovery.
"""
from tic197_plates import *
from scipy.optimize import least_squares
from scipy.linalg import qr,svd
from types import SimpleNamespace
from functools import lru_cache
SM=REG/'sm';SM.mkdir(exist_ok=True)
def coord(year):
    p=np.array([star(year,k)for k in [AID,BID]])
    return p,skypos(p[:,0],p[:,1],*p[0])
def frames():
    return pd.read_csv(REG/'skymapper.csv')
def ell(dx,dy,a,b,c,beta,wing):
    """Elliptic Moffat parametrized by scale and ellipticity in tangent plane."""
    R=(dx*np.exp(b)+c*dy)**2+(dy*np.exp(-b))**2
    return (1.-wing)*(1.+R/a**2)**(-beta)+wing*np.exp(-.5*R/(1.80*a)**2)
@lru_cache(40)
def stamp(file):
    h=fits.getheader(ARC/file)
    obj=fits.getdata(ARC/file).astype(float)
    w=WCS(h,naxis=2);M=w.pixel_scale_matrix*3600.
    when=Time(h['MJD-OBS'],format='mjd').jyear if 'MJD-OBS' in h else frames().set_index('file').loc[file,'epoch']
    pos,ab=coord(when)
    pix=w.all_world2pix(pos,0)
    y,x=np.indices(obj.shape);dx=x-pix[0,0];dy=y-pix[0,1]
    e=M[0,0]*dx+M[0,1]*dy;n=M[1,0]*dx+M[1,1]*dy
    r=np.hypot(e,n);r2=np.hypot(e-ab[1,0],n-ab[1,1])
    R=np.minimum(r,r2)
    sky=obj[(R>10.)&(R<17.)]
    bg=np.nanmedian(sky);noise=max(1.4826*np.nanmedian(abs(sky-bg)),6.)
    good=(R<8.75)&np.isfinite(obj)
    assert np.nanmax(obj[good])<min(h['SATURATE'],h['SATMASK'])
    scale=np.sqrt(np.abs(np.linalg.det(M)))
    g=dict(file=file,date=h['DATE-OBS'],year=when,x_air=h.get('AIRMASS'),qa=h['QAFWHM'],band=h['FILTER'].strip()[0],
        apix=scale,sky=bg,noise=noise)
    A=np.nanmax(obj[r<2.])-bg;B=np.nanmax(obj[r2<2.])-bg
    see=np.clip(h['QAFWHM'],1.,4.)
    initial=np.r_[A,0.,0.,B,ab[1],see*.84,0.,0.,2.6,.01,0.,0.,0.]
    lo=np.r_[.4*A,-1.8,-1.8,.3*B,ab[1]-1.9,.6,-.43,-.56,1.25,0.,-200.,-18.,-18.]
    hi=np.r_[1.8*A,1.8,1.8,2.2*B,ab[1]+1.9,8.,.43,.56,8.,.14,200.,18.,18.]
    return SimpleNamespace(**g,f=obj[good]-bg,ab=ab,e=e[good],n=n[good],ini=initial,lo=lo,hi=hi)
def estimate(s,add=None,no_wing=False):
    x,y=s.e,s.n;F=s.f if add is None else s.f+add
    eps=np.sqrt(s.noise**2+np.maximum(F,0.))
    def pred(p):
        a,u,v,b,r,t=p[:6];c=p[6:11];l=p[11:]
        return a*ell(x-u,y-v,*c)+b*ell(x-r,y-t,*c)+l[0]+x*l[1]+y*l[2]
    def optimize(nw):
        hi=s.hi.copy();ini=s.ini.copy()
        if nw:
            hi[10]=1.e-7;ini[10]=1.e-8
        return least_squares(lambda p:(pred(p)-F)/eps,ini,bounds=(s.lo,hi),x_scale='jac',max_nfev=100,ftol=1.e-8,loss='soft_l1',f_scale=2.8)
    fit=optimize(no_wing)
    p=fit.x
    res=F-pred(p)
    ws=np.sqrt(1.+(res/eps/2.8)**2)**-.5/eps
    # Local weighted derivative basis with free mean sky and gradient
    change=np.maximum(1.e-6,np.abs(p)*1.e-6)
    jac=np.array([(pred(p+v)-pred(p-v))/(2.*d)for v,d in zip(np.diag(change),change)]).T
    use=np.full(len(p),True)
    if no_wing or p[10]<.00002:use[10]=False
    J=jac[:,use]*ws[:,None]
    q,_=qr(J,mode='economic')
    cov=np.linalg.pinv(J.T@J)
    A,B=p[:3],p[3:6]
    delta=B[1:]-A[1:]
    da=delta-s.ab[1]
    ratio=B[0]/A[0]
    residual=res*ws
    residual-=q@(q.T@residual)
    # geometric mean FWHM
    r=np.linspace(0.,6.,301)
    width=2.*np.interp(.5,ell(r,0.,p[6],0.,0.,*p[9:11])[::-1],r[::-1])
    s0=star(2026.6);now=star(s.year)
    shift=skypos(np.array([s0[0]]),np.array([s0[1]]),*now)[0]
    stats=dict(file=s.file,band=s.band,year=s.year,qa=s.qa,airmass=s.x_air,ratio=ratio,dm=-2.5*np.log10(ratio),e=delta[0],n=delta[1],
       rms=np.sqrt(np.mean((res/eps)**2)),noise=s.noise,pA=A[0],pB=B[0],fwhm=width,beta=p[9],wing=p[10],
       wingoff=no_wing,success=fit.success,outliers=np.sum(abs(res)>6.*eps),shift_e=shift[0],shift_n=shift[1],
       dE=da[0],dN=da[1],xw=p[7],yw=p[8],errE=np.sqrt(cov[1,1]+cov[4,4]-2.*cov[1,4]),errN=np.sqrt(cov[2,2]+cov[5,5]-2.*cov[2,5]))
    def model(e,n,staridx=0):
        dx,dy=np.broadcast_arrays(e,n)
        center=(A,B)[staridx]
        v=ell(x[None]-center[1]-dx.reshape(-1,1),y[None]-center[2]-dy.reshape(-1,1),*p[6:11])
        return v*center[0]
    def measure(e,n,staridx=0):
        u=model(e,n,staridx)*ws[None]
        raw=np.sum(u*u,1)
        H=u@q
        dd=np.maximum(raw-np.sum(H*H,1),1.e-20)
        dn=u@residual
        return dn,dd,dd/raw
    return SimpleNamespace(model=model,stat=stats,measure=measure,delta=delta,shift=shift,p=p,frame=s)
@lru_cache(80)
def fit(file,nw=False):return estimate(stamp(file),no_wing=nw)
def fitsm(bands='griz',nw=False):
    z=[fit(r.file,nw) for r in frames().itertuples() if r.band in bands]
    assert all(v.stat['success'] for v in z)
    return z
def photometry():
    z=fitsm('uvgriz');d=pd.DataFrame([v.stat for v in z])
    d.to_csv(SM/'fits.csv',index=False)
    print(d.groupby('band')[['dm','fwhm','rms','dE','dN']].agg(['median','std']).round(4).to_string(),flush=True)
    print(d[d.band.isin(list('griz'))].groupby(d.year.round(0))[['dE','dN','errE','errN']].median().round(4))
def trial(v,e,n,sky=True,idx=0):
    # Stationary at the specified offset from the 2026 position.
    if sky:
        offset=v.shift.copy()
        if idx:
            st0=star(2026.60,BID);st=star(v.frame.year,BID)
            offset=skypos(np.array([st0[0]]),np.array([st0[1]]),*st)[0]
        e=e+offset[0];n=n+offset[1]
    return v.measure(e,n,idx)
def evaluate(z,tag,idx=0,sky=False):
    full=[]
    th=np.arange(64)*2.*np.pi/64.
    radii=np.array([0.,.33,.5,.75,1.,1.3,1.5,2.,2.5,3.,4.,5.,6.])
    for v in z:
        r,t=np.meshgrid(radii,th,indexing='ij')
        e=(r*np.cos(t)).ravel();n=(r*np.sin(t)).ravel()
        u,d,resp=trial(v,e,n,sky,idx)
        full.append(pd.DataFrame(dict(band=v.frame.band,label=tag,file=v.frame.file,r=r.ravel(),angle=t.ravel(),e=e,n=n,num=u,den=d,
                         response=resp,rms=v.stat['rms'],year=v.stat['year'])))
    a=pd.concat(full,ignore_index=True);a['star']='AB'[idx];a['fixed']=sky
    a.to_parquet(SM/(tag+'.parquet'),index=False)
    return a
def contrast(a,bands='riz'):
    # Orthogonalize angular structure empirically. Use maximum residual
    # absolute amplitude plus 5x formal errors, in addition to a robust
    # angle-sampling scatter. Exclude near-complete template degeneracy.
    red=a[a.band.isin(list(bands))].copy()
    red['weight']=np.maximum(1.,red.rms)**-2
    v=red.assign(num=red.num*red.weight,den=red.den*red.weight)
    b=v.groupby(['r','angle']).agg(num=('num','sum'),den=('den','sum'),resp=('response','mean')).reset_index()
    b['q']=b.num/b.den;b['err']=1./np.sqrt(b.den)
    rows=[]
    for rr,group in b.groupby('r'):
        if rr==0 and not a.fixed.iloc[0]:continue
        d=group.q.to_numpy()
        rows.append(dict(name=a.label.iloc[0],bands=bands,r=rr,q50=np.median(d),sigma50=np.median(group.err),qlo=d.min(),qhi=d.max(),scatter=np.std(d),
                    qlim=(np.abs(d)+5.*group.err).max(),delta_mag=-2.5*np.log10((np.abs(d)+5.*group.err).max()),resp_min=group.resp.min()))
    return rows,b
def survey():
    rows=[]
    for nw in [False,True]:
        z=fitsm(nw=nw)
        for idx in [0,1]:
            for fixed in [True,False]:
                name='AB'[idx]+('_sky' if fixed else '_bound')+('_plain' if nw else '')
                c=evaluate(z,name,idx,fixed)
                for b in ['griz','riz','i','z','r','g']:
                    v,curve=contrast(c,b);rows+=v
                    if b=='riz':curve.to_csv(SM/(name+'_angular.csv'),index=False)
                print(name,flush=True)
        v=pd.DataFrame(rows);v.to_csv(SM/'sensitivity.csv',index=False)
    print(v[(v.bands=='riz')&(v.name=='A_sky')].round(4).to_string(index=False))
if __name__=='__main__':
    photometry();survey()
