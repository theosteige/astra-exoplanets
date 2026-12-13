"""Whole-sector, correlated noise fits. Conditional on previous transit clocks.
Blind means no knowledge of the new transit is used by detrending.
A second, masked reduction tests whether the blind GP absorbed the signal.
"""
from tic425_leo import *
from celerite2 import terms,GaussianProcess,driver
from astropy.timeseries import LombScargle
from scipy.optimize import minimize
from scipy.signal import find_peaks
from scipy.ndimage import median_filter
import json, warnings
SALL=[13]+SECS
AC=HOME/'activity';AC.mkdir(exist_ok=True)
@lru_cache(80)
def series(s,source='pdc',nb=6):
    v,y=residual(T,s,source)
    if s==13:nb=1
    q=v.ok.copy()
    # TESS FFI products without per-point SAP errors.
    sc=np.median(y[q]); f=1.e6*(y[q]/sc-1)/v.fac
    t=v.t[q]
    white=mad(np.diff(f)[np.diff(t)<v.dt*1.6])/np.sqrt(2)
    e=1.e6*v.e[q]/v.y[q]/v.fac
    if not .3*white<np.median(e)<2*white:e=np.full_like(t,white)
    # Only isolated spikes. No lower cut on transit depths.
    df=f-median_filter(f,size=5,mode='nearest')
    valid=abs(df)<8*white
    ii=np.flatnonzero(q)[valid]//nb
    w=e[valid]**-2
    den=np.bincount(ii,weights=w)
    n=np.bincount(ii)
    ok=n>=max(1,nb//2)
    avg=lambda x:np.bincount(ii,weights=x[valid]*w)[ok]/den[ok]
    tt=avg(t);err=den[ok]**-.5;f=avg(f)
    # Each separate orbit gets a different offset. No cross-gap conditioning.
    seg=np.cumsum(np.r_[0,np.diff(tt)>.35])
    # Treat tiny islands within long gaps as missing.
    keep=np.bincount(seg)[seg]>max(4,.35/(v.dt*nb))
    t=tt[keep];err=err[keep];f=f[keep];seg=seg[keep]
    tx=t+(seg-seg[0])*800.
    X=np.array([(seg==j)*1. for j in np.unique(seg)]).T
    d=SimpleNamespace(t=t,err=err,y=f,gap=seg,X=X,tx=tx,s=s,nb=nb,dt=v.dt*nb,raw=avg(y[q])[keep],n=len(t),wn=white)
    return d
def periods(s,source):
    # QLP high-pass filtered data are not suitable rotation measurements
    d=series(s,source)
    out=np.ones(len(d.y),bool)
    for m in models():out&=abs(delta(d.t,m.period,m.epoch))>.8*m.days
    ls=LombScargle(d.t[out],d.y[out],d.err[out])
    f=np.linspace(1/35,.9,12000);p=ls.power(f)
    peaks=find_peaks(p)[0]
    pick=peaks[np.argsort(-p[peaks])[:3]]
    b=body(0)
    pf=ls.power(1/b.period)
    rot=ls.power(1/9.226436)
    return dict(sec=s,src=source,n=d.n,nseg=d.X.shape[1],span=np.ptp(d.t),s_w=d.wn,sd=np.std(d.y[out]),top=1/f[p.argmax()],power=p.max(),rot=rot,planet=pf,peaks=','.join('%.3f'%(1/f[i])for i in pick))
def kernel(theta,kind='sho',short=True):
    a,r,b,c,e=np.exp(theta)
    if kind=='sho':
        k=terms.SHOTerm(sigma=a,rho=r,Q=1.2)
    elif kind=='rot':
        k=terms.RotationTerm(sigma=a,period=r,Q0=1.5,dQ=.5,f=.55)
    elif kind=='mat':
        k=terms.Matern32Term(sigma=a,rho=r)
    elif kind=='smooth':
        k=terms.SHOTerm(sigma=a,rho=r,Q=2.5)
    if short:k+=terms.Matern32Term(sigma=b,rho=c)
    return k
def gram(g,Y):
    A=np.asarray(Y,dtype='f8',order='C')
    Z=np.empty_like(A)
    driver.solve_lower(g._t,g._c,g._U,g._W,A,Z)
    return Z.T@(Z/g._d[:,None])
def likelihood(z,d,kind='sho',protect=False,ret=False):
    if protect:
        m=body(0)
        select=abs(delta(d.t,m.period,m.epoch))>.825*m.days
    else:select=slice(None)
    t=d.tx[select];x=d.X[select];y=d.y[select];err=d.err[select]
    gp=GaussianProcess(kernel(z,kind))
    gp.compute(t,diag=(err*np.exp(z[4]))**2)
    a=gram(gp,np.column_stack([y,x]))
    alpha=np.linalg.solve(a[1:,1:],a[1:,0])
    if ret:return gp,alpha,select
    return -.5*(np.log(gp._d).sum()+np.linalg.slogdet(a[1:,1:])[1]+a[0,0]-alpha@a[1:,0]+(len(y)-len(alpha))*np.log(2*np.pi))
def fit(s,source,kind,protect=False,nb=6):
    d=series(s,source,nb)
    key=f'{s}_{source}_{kind}_{int(protect)}_{nb}'
    p=AC/(key+'.json')
    if p.exists():return json.loads(p.read_bytes())
    # Wide hyperparameter ranges, shrink only the photometric scale.
    lo=np.array([15.,.5 if kind=='mat'else 1.5,1.,.012,.65])
    hi=np.array([60000.,40.,8000.,.9,2.0])
    def fn(z):
        try:
            return -likelihood(z,d,kind,protect)+.5*(z[-1]/.14)**2
        except (ValueError,np.linalg.LinAlgError,RuntimeError):return np.inf
    fits=[]
    for period in ([1.1,4.] if kind=='mat'else[4.,9.2264,19.]):
        z=np.log([max(40.,np.std(d.y)),period,280.,.135,1.])
        opt=minimize(fn,z,method='L-BFGS-B',bounds=list(zip(np.log(lo),np.log(hi))),options={'ftol':1.e-11,'maxiter':170})
        fits.append(opt)
    opt=min(fits,key=lambda o:o.fun)
    a,r,b,c,e=np.exp(opt.x)
    rec=dict(s=s,source=source,kind=kind,protect=protect,nb=nb,key=key,A=a,P=r,B=b,rho=c,scale=e,n=d.n,ln=-opt.fun,success=bool(opt.success),theta=opt.x.tolist())
    p.write_text(json.dumps(rec,indent=1))
    return rec
def predict(s,source,kind,protect=False,nb=6):
    pars=fit(s,source,kind,protect,nb)
    z=pars['theta'];d=series(s,source,nb)
    g,b,i=likelihood(z,d,kind,protect,True)
    y=d.y-d.X@b
    # Predict only low-frequency component for detrending. Avoid learning dips.
    slow=g.predict(y[i],d.tx,kernel=kernel(z,kind,False),return_var=False)
    fast=g.predict(y[i],d.tx,return_var=False)-slow
    return d,y,slow,fast,np.exp(z[-1])
def evidence(s,source,kind,protect=False,nb=6):
    pars=fit(s,source,kind,protect,nb)
    z=pars['theta'];d=series(s,source,nb)
    g,b,i=likelihood(z,d,kind,False,True)
    m=body(0);tr=template(m,delta(d.t,m.period,m.epoch),d.dt)
    A=gram(g,np.column_stack([d.y,-tr,d.X]))
    C=A[:2,:2]-A[:2,2:]@np.linalg.solve(A[2:,2:],A[2:,:2])
    num=C[0,1];den=C[1,1]
    return dict(**pars,num=num,den=den,depth=num/den,sig=den**-.5,z=num/den**.5,delta=num*m.depth-.5*den*m.depth**2)
def test(kinds=('sho','mat','rot','smooth'),sources=('pdc','sap'),nbs=(6,)):
    rows=[]
    for nb in nbs:
        for source in sources:
            for kind in kinds:
                for pr in [False,True]:
                    r=[]
                    for s in SALL:
                        a=evidence(s,source,kind,pr,nb)
                        rows.append(a);r.append(a)
                    v=pd.DataFrame(r)
                    df=v[v.s!=13]
                    print(source,kind,pr,nb,'z',np.round(v.z.values,2),'joint',round(df.num.sum()/df.den.sum()**.5,2),'depth',round(df.num.sum()/df.den.sum(),1),'pred13',round(v.delta.iloc[0],2),flush=True)
    df=pd.DataFrame(rows).drop(columns='theta')
    df.to_csv(AC/('fit_'+str(nbs[0])+'.csv'),index=False)
def leo(source,kind,protect,extra,nb=6,full=False):
    h=star(T); m=cand(T)
    st=dict(mass=h.M,rad=h.R,e_mass=h.em,e_rad=h.er,rho=h.M/h.R**3,Teff=h.teff,e_Teff=150.,u1=h.u,u2=h.v)
    name=f'{source}_{kind}_{int(protect)}_{int(extra)}_{nb}_{int(full)}'
    path=AC/f'leo_{name}.csv'
    if path.exists():return
    stack=[]
    for s in (SALL if extra else SECS):
        d,y,slow,fast,fac=predict(s,source,kind,protect,nb)
        f=y-slow-(fast if full else 0.)
        stack.append(np.column_stack([d.t,d.raw/np.median(d.raw),1.+f*1.e-6,d.err*fac*1.e-6]))
    x,r,y,err=np.vstack(stack).T
    assert (np.diff(x)>0).all()
    tl=TCELightCurve(T,x,r,y,err,m.period,m.epoch,m.days,planetno=3)
    tl.compute_flux_metrics(st,verbose=False)
    fa=io.StringIO();fp=io.StringIO()
    with contextlib.redirect_stdout(fa):f1=check_thresholds(tl.metrics,'FA',verbose=True)
    with contextlib.redirect_stdout(fp):f2=check_thresholds(tl.metrics,'FP',verbose=True)
    rec=dict(run=name,source=source,kind=kind,protect=protect,extra=extra,nb=nb,full=full,FA=int(f1),FP=int(f2),fa_details=' | '.join(fa.getvalue().strip().splitlines()),fp_details=' | '.join(fp.getvalue().strip().splitlines()),**tl.metrics)
    pd.DataFrame([rec]).to_csv(path,index=False)
    print(name,'MES',round(rec['MES'],2),'valid',rec['new_N_transit'],rec['N_transit'],'FA',rec['fa_details'][:150],'FP',rec['fp_details'][:140],flush=True)
def testleo():
    for nb in [6]:
        for kind in ['sho','rot','mat','smooth']:
            for source in ['pdc','sap']:
                for pr in [False,True]:
                    for extra in [False,True]:
                        for full in [False,True]:
                            try:leo(source,kind,pr,extra,nb,full)
                            except Exception:traceback.print_exc(limit=3)
    pd.concat([pd.read_csv(p)for p in sorted(AC.glob('leo_*.csv'))],ignore_index=True).to_csv(HOME/'leo_gp.csv',index=False)
if __name__=='__main__':
    if 'ls'in sys.argv:
        r=pd.DataFrame([periods(s,source) for source in ['pdc','sap'] for s in SALL]);r.to_csv(AC/'ls.csv',index=False)
        print(r.round(4).to_string(index=False))
    if 'fit'in sys.argv:test()
    if 'extra'in sys.argv:test(kinds=['sho','rot'],nbs=(3,9))
    if 'leo'in sys.argv:testleo()
