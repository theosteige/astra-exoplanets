"""Exploratory masked and profile photometry in the 4th event window.
Methods after the original untrimmed measurement. Distinct apertures are
sensitivity checks and not different observations.
"""
from toi2493_cut import *
from scipy.ndimage import median_filter
from scipy.special import logsumexp,softmax
from celerite2 import driver,terms,GaussianProcess
from scipy.linalg import cholesky
from functools import lru_cache

def mad1(y):
    return np.median(np.abs(np.diff(y)-np.median(np.diff(y))))*1.4826/np.sqrt(2)
def extra(sec=110):
    t,q,v,e,sky,net,err,ap,rad=phot(sec)
    good=(q==0)&np.isfinite(t+v+e+sky)&(e>0.)&(v>0)
    # 3% excursion from a 31-frame median is at least 10x point scatter.
    ref=median_filter(v[good],size=31,mode='nearest')
    bad=np.flatnonzero(good)[abs(v[good]/ref-1)>.03]
    good[bad]=False
    print('bad',len(bad),np.round(t[bad][:30],6))
    t,q,v,e,sky,net,err=[a[good] for a in (t,q,v,e,sky,net,err)]
    xy=np.indices(ap.shape)[::-1].reshape(2,-1).T.astype(float)
    med=np.median(net,0).ravel()
    f=net.reshape(len(t),-1)
    err=err.reshape(len(t),-1)
    var=np.median(err,0)**2
    rad=rad.ravel();ap=ap.ravel()
    assert np.isfinite(f).all() and np.isfinite(err).all()
    # Estimate a scalar offset per frame relative to the typical frame
    # using all outer pixels, and a second one using a smaller annulus.
    d=f-med[None]
    outer=rad>3.25
    ref=(rad>3.25)&(med<20)
    common=np.median(d[:,outer],1)
    plane=np.c_[np.ones(len(med)),(xy-6)/6,((xy-6)/6)**2,((xy-6)/6).prod(1)]
    alt=d[:,ref]@np.linalg.pinv(plane[ref,:3]).T@plane[:,:3].T
    sky2=d[:,ref]@np.linalg.pinv(plane[ref]).T@plane.T
    # Profile, differential flux, two empirical image translations and flat background.
    inn=rad<=2.5
    grad=np.column_stack([np.gradient(med.reshape(13,13),axis=i).ravel() for i in [1,0]])
    # Empirical translations from the bright pixels after projecting away total flux.
    profile=med[inn]
    profile=profile/profile.sum()
    residual=(d-alt)[:,inn]
    delta=residual-residual.sum(1)[:,None]*profile
    _,_,modes=np.linalg.svd(delta,full_matrices=False)
    def prof(col):
        mat=np.zeros((len(med),len(col[0])+2))
        mat[inn,0]=profile
        mat[inn,1:-1]=col
        mat[:,-1]=1
        incl=inn|ref
        W=mat[incl].T/var[incl]
        b=np.linalg.solve(W@mat[incl],W)
        return (d[:,incl]@b.T)
    A=prof(modes[:2].T);B=prof(grad[inn])
    with np.errstate(invalid='ignore',divide='ignore'):
        cx,cy=(((f-alt)[:,inn]@xy[inn])/(f-alt)[:,inn].sum(1)[:,None]).T
    table={'time':t,'sky':sky,'cx':cx,'cy':cy,'dx':A[:,1],'dy':A[:,2],'offset':common,
           'sky_gradient':alt[:,ap].mean(1),
           'profile':np.median(f[:,inn].sum(1))+A[:,0],
           'grad':np.median(f[:,inn].sum(1))+B[:,0]}
    for r in [1,1.3,1.5,1.8,2,2.5,3]:
        mask=rad<=r
        for name,adj in [('med',0),('ring',common[:,None]),('plane',alt),('quad',sky2)]:
            table[f'{name}{r}']=(f-adj)[:,mask].sum(1)
    return pd.DataFrame(table)
def baseline(a,tm,kind):
    x=(a.time.to_numpy()-tm)
    cols=[np.ones(len(x)),x]
    if kind.startswith('quad'):cols.append(x*x)
    if 'xy' in kind:cols.extend([a.cx.to_numpy(),a.cy.to_numpy()])
    if 'mode' in kind:cols.extend([a.dx.to_numpy(),a.dy.to_numpy()])
    if 'sky' in kind:cols.extend([a.sky.to_numpy(),a.sky_gradient.to_numpy()])
    mat=np.column_stack(cols)
    mat[:,1:]-=mat[:,1:].mean(0)
    mat[:,1:]/=mat[:,1:].std(0)
    return mat
def cells(t,y,sig,M,H,fine=False):
    # y = M b - H[:,j]*depth + GP(t) + uncorrelated errors
    # Return relative loglike = L0 + B*depth - .5*C*depth^2 after
    # analytically removing M under an improper flat prior shared by both models.
    z=np.ascontiguousarray(np.column_stack((M,y,H)),dtype='d');u=np.empty_like(z)
    k=M.shape[1];results=[]
    sz=(14,12) if fine else (8,7)
    for amp in np.geomspace(25,20000,sz[0]):
        for rho in np.geomspace(.018,4.,sz[1]):
            gp=GaussianProcess(terms.Matern32Term(sigma=amp,rho=rho))
            gp.compute(t,diag=np.broadcast_to(np.asarray(sig)**2,t.shape))
            driver.solve_lower(gp._t,gp._c,gp._U,gp._W,z,u)
            g=u.T@(u/gp._d[:,None])
            n=g[:k,:k]
            s=g[k:,k:]-g[k:,:k]@np.linalg.solve(n,g[:k,k:])
            l0=-.5*(np.log(gp._d).sum()+np.linalg.slogdet(n)[1]+s[0,0])
            results.append(np.r_[l0,amp,rho,-s[0,1:],np.diag(s)[1:]])
    a=np.array(results)
    m=(a.shape[1]-3)//2
    return a[:,0],a[:,1:3],a[:,3:3+m],a[:,3+m:]
def mixture(L,B,C,center=0.,sig=5e3):
    # all trial templates equiprobable
    var=1/(C+sig**-2);est=(B+center/sig**2)*var
    delta=.5*(est**2/var-center**2/sig**2+np.log(var/sig**2))
    l=L[:,None]-logsumexp(L)+delta
    wt=softmax(l);dep=(est*wt).sum()
    se=np.sqrt((wt*(var+(est-dep)**2)).sum())
    return dep,se,logsumexp(l)-np.log(l.shape[1]),wt
def extract(a,key,mid,baseline_type,span,wd=WIDTH,fine=False,offsets=None):
    sub=a.loc[abs(a.time-mid)<span]
    t=sub.time.to_numpy()-mid
    if (np.sum(abs(t)<wd/2)<.68*wd*360 or
        np.sum((t<-.6*wd)&(t>-1.55*wd))<42 or np.sum((t>.6*wd)&(t<1.55*wd))<42):return
    raw=sub[key].to_numpy()
    y=(raw/np.median(raw)-1)*1e6
    sig=mad1(y)
    M=baseline(sub,mid,baseline_type)
    h=trapezoid(t,wd) if offsets is None else trapezoid(t[:,None]-offsets,wd)
    L,g,B,C=cells(t,y,sig,M,h,fine)
    dep,se,e,w=mixture(L,B,C)
    df,sf,ef,wf=mixture(L,B,C,1620,220)
    ret=dict(key=key,baseline=baseline_type,halfspan=span,mid=mid,n=len(t),nt=sum(abs(t)<wd/2),sigma=sig,
        depth=dep,err=se,snr=dep/se,log_e_free=e,log_e_pred=ef,log_e_fixed=logsumexp(L[:,None]+B*1620-.5*C*1620**2)-logsumexp(L)-np.log(B.shape[1]))
    if offsets is not None:
        p=wf.sum(0)
        ret.update(shift=p@offsets*24,shift_err=np.sqrt(p@(offsets**2)-(p@offsets)**2)*24)
    return ret
def table(sec=110,force=False):
    file=out/f's{sec}_flux.parquet'
    if force or not file.exists():
        a=extra(sec)
        a.to_parquet(file)
    else:a=pd.read_parquet(file)
    return a
if __name__=='__main__':
    a=table(force='force' in sys.argv)
    if 'explore' in sys.argv:
        v=[]
        for key in a.columns[8:]:
            for kind in ['linear','quad','xy_sky','mode_sky']:
                for span in [.6,1.,1.8]:
                    v.append(extract(a,key,PRED,kind,span,fine=True))
            print(key,'nominal',np.round([v[-11][l] for l in ['sigma','depth','err','snr','log_e_pred']],2),flush=True)
        d=pd.DataFrame(v)
        d.to_csv(out/'s110_exploratory.csv',index=False)
        print(d.snr.describe())
    if 'controls' in sys.argv:
        v=[]
        for key,kind in [('med2','linear'),('profile','linear'),('plane2','linear'),('profile','mode_sky')]:
            for mid in np.arange(-85,45)*.2792+PRED:
                row=extract(a,key,mid,kind,1.,fine=True)
                if row:v.append(row)
            d=pd.DataFrame(v)
            s=d[(d.key==key)&(d.baseline==kind)]
            print(key,kind,len(s),s.snr.max(),s.snr.min(),s.nlargest(3,'log_e_pred')[['mid','depth','err','log_e_pred']].round(3).values)
            d.to_csv(out/'s110_controls.csv',index=False)
    if 'shift' in sys.argv:
        v=[]
        for key in ['med2','med1','profile','plane2','ring1.8','grad','quad2']:
            for kind in ['linear','quad','mode_sky']:
                v.append(extract(a,key,PRED,kind,1.,offsets=np.arange(-90.,91,3)/1440))
        d=pd.DataFrame(v)
        d.to_csv(out/'s110_shift.csv',index=False)
        print(d[['key','baseline','depth','err','shift','shift_err','log_e_pred']].round(3).to_string(index=False))

