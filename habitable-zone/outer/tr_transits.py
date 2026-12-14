"""Nightly sign-symmetric event search and blinded injection checks."""
from tr_fetch import *
from scipy.special import ndtr
WIDTHS=np.array([.45,.56,.70,.875,1.094,1.368,1.710])
STEP=3./60.
SCALE=.0091577
def mad(x):
    x=x[np.isfinite(x)]
    return 1.4826*np.median(abs(x-np.median(x)))if len(x)>1 else 0.
def trap(u):return np.clip((.5-np.abs(u))/.10,0.,1.)
def positive(A):
    good=A[np.isfinite(A)];s=np.median(good)if len(good)else np.nan
    return A/s-1. if s>0 else np.full_like(A,np.nan)
def binning(t,A):
    # Remove invalid comparison observations without clipping either tail of target variability.
    t0=np.floor(t[0]);h=(t-t0)*24.
    valid=np.isfinite(A[:,:3]).all(axis=1)&(A[:,0]>0)&(A[:,2]>0)
    h=h[valid];A=A[valid]
    if len(h)<20:return t0,np.empty(0),np.empty((0,4))
    vals=np.column_stack([positive(a)for a in A.T])
    take=np.isfinite(vals[:,:3]).all(axis=1)
    h=h[take];vals=vals[take];g=np.floor(h/STEP).astype(int)
    tm=[];Y=[]
    for s in np.unique(g):
        idx=g==s
        tm.append(np.median(h[idx]));z=vals[idx]
        Y.append([np.median(p[np.isfinite(p)])if np.isfinite(p).any()else np.nan for p in z.T])
    return t0,np.array(tm),np.array(Y).reshape(-1,4)
def fit(h,Z,X,sds):
    # Frisch-Waugh projection onto baseline and companion nuisance columns.
    Q=np.linalg.qr(X,mode='reduced')[0]
    c=h-Q@(Q.T@h);ss=c@c
    if ss<1.:return None
    coef=-c/ss
    d=coef@Z
    resid=Z-Q@(Q.T@Z)+c[:,None]*d
    amp=np.median(abs(resid-np.median(resid,axis=0)),axis=0)*1.4826
    se=np.maximum(amp,.65*np.asarray(sds))/np.sqrt(ss)
    # A sandwich covariance from adjacent 12-minute bins, with two block phases.
    for offset in [0,2]:
        group=(np.arange(len(Z))+offset)//4
        starts=np.r_[0,np.flatnonzero(np.diff(group))+1]
        block=np.add.reduceat(coef[:,None]*resid,starts,axis=0)
        red=np.sqrt((block**2).sum(axis=0)*len(block)/max(1,len(block)-1))
        se=np.maximum(se,red)
    return d,np.maximum(se,.00008),d/np.maximum(se,.00008)
def scene(y):
    return np.array([max(1.e-4,mad(np.diff(a))/np.sqrt(2.))for a in y.T])
def local(h,y,ti,w,sds):
    u=(h-ti)/w;ok=np.abs(u)<=1.40
    u=u[ok];a=y[ok]
    core=np.abs(u)<.40;left=u<-.66;right=u>.66
    if core.sum()<5 or min(left.sum(),right.sum())<3:return
    central=u[core]
    if np.ptp(central)<.45 or np.diff(central).max()>.29:return
    t=trap(u);X=np.column_stack((np.ones_like(u),u));raw=fit(t,a[:,:3],X,sds[:3])
    if raw is None:return
    F=a[:,[0,2]];ef=np.std(F,axis=0);F=F[:,ef>1.e-7]
    baseline=np.column_stack((X,(F-F.mean(axis=0))/np.maximum(F.std(axis=0),1.e-6)))
    adjusted=fit(t,a[:,1:2],baseline,sds[1:2])
    if adjusted is None:return
    good=np.isfinite(a[:,3]);frac=good[core].mean();clean=None
    if frac>=.65 and good[left].sum()>=3 and good[right].sum()>=3:
        clean=fit(t[good],a[good,3:4],X[good],sds[3:4])
    d0=raw[0][1];d=adjusted[0][0];zc=clean[2][0]if clean is not None else np.nan
    dc=clean[0][0]if clean is not None else np.nan
    z0=raw[2][1];z=adjusted[2][0];sz=1 if d>=0 else -1
    dz=min(sz*z0,sz*z)
    score=min(dz,1.5*sz*zc)if np.isfinite(zc)else -np.inf
    valid=abs(raw[2][0])<5. and abs(raw[2][2])<5. and (.40<=d0/d<=2.0 if d else False)
    eligible=valid and score>0 and (.40<=dc/d<=1.8 if d else False)
    return dict(hour=ti,width=w,sign=sz,ncore=int(core.sum()),sides=int(min(left.sum(),right.sum())),raw=d0,depth=d,error=adjusted[1][0],clean=dc,z0=z0,za=z,zc=zc,alc=raw[2][0],fwhm=raw[2][2],core_clean=frac,dual=dz,score=score,aux=int(valid),eligible=int(eligible))
def search(t0,h,Y,Rstar,centers=None,widths=WIDTHS):
    if len(h)<16:return [],0
    sds=scene(Y);records=[];tests=0
    if centers is None:centers=np.arange(np.ceil(h[0]/STEP),np.floor(h[-1]/STEP)+1)*STEP
    for w in widths:
        for ti in centers:
            if ti+.66*w>=h[-1]or ti-.66*w<=h[0]:continue
            tests+=1;a=local(h,Y,ti,w,sds)
            if a is None:continue
            rp=Rstar*np.sqrt(abs(a['depth']))/SCALE
            a.update(hjd=t0+ti/24.,rp=rp,physical=int(.50<=rp<=2.50))
            records.append(a)
    return records,tests
def peaks(records,tests):
    rows=[]
    for sign in [1,-1]:
        pool=[x for x in records if x['sign']==sign]
        for tag,key in [('any','dual'),('vetted','score')]:
            v=[x for x in pool if tag=='any'or x['eligible']and x['physical']]
            if v:rows.append(dict(kind=tag,**max(v,key=lambda x:x[key]),trials=tests))
    return rows
def artificial():
    # Test both signs on equal, mirrored correlated noise and the same nuisance series.
    rng=np.random.default_rng(103042);t=2450000.+np.arange(0,6.,1./80.)/24.
    u=(t-t[0])*24.-3.0;H=trap(u/.875);Z=rng.normal(0,.0025,(len(t),4))
    a=Z[:,0]+.008*np.sin(2.*u);f=Z[:,1]+.02*np.sin(4.2*u+.3)
    delta=(1.6*SCALE/.13)**2
    result=[]
    for sign in [1,-1]:
        raw=sign*(Z[:,2]+.3*a+.1*f-.0008*u-delta*H)
        clean=sign*(Z[:,3]-delta*H)
        A=np.column_stack((1.+a,1.+raw,4.*(1.+f),1.+clean))
        t0,h,Y=binning(t,A);v,n=search(t0,h,Y,.13)
        q=peaks(v,n);z=next(x for x in q if x['sign']==sign and x['kind']=='vetted')
        if abs(z['hour']-3.)>.16 or abs(z['rp']-1.6)>.28 or z['score']<7.:raise ValueError('synthetic event')
        result.append({k:round(float(z[k]),7)for k in ['hour','width','score','rp','sign']})
    if not np.isclose(result[0]['score'],result[1]['score'],rtol=.02):raise ValueError('sign reversal')
    return result
if __name__=='__main__':print(artificial())
