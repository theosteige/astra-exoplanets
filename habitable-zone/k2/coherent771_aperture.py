"""Roll correction without using the candidate windows as local fit inputs."""
from coherent771 import *
from scipy.interpolate import BSpline
from scipy.linalg import solve


def outside(t):
    e,p,d=clock()
    return abs(phase(t,p/2,e))>max(1.70*d,.17)


def surface(x,raw,span,roll,cross,neighbors,degree):
    # Avoid fitting the central 0.40 d and all candidate and opposite phases.
    # Use position telemetry, never flux centroids, as the roll predictor.
    t=x.time.to_numpy()
    valid=x.keep.to_numpy()&np.isfinite(x[['x','y',raw]]).all(axis=1).to_numpy()
    pixels=np.column_stack([t/span,x.x/roll,x.y/cross])
    f=x[raw].to_numpy()
    train=valid&outside(t)
    out=np.full(len(t),np.nan)
    neff=out.copy()
    sc=out.copy()
    base=out.copy()
    obs=np.flatnonzero(valid)
    ref=np.flatnonzero(train)
    dist,index=cKDTree(pixels[ref]).query(pixels[obs],k=neighbors+48,workers=1)
    for a,j in enumerate(obs):
        ix=ref[index[a]]
        keep=np.flatnonzero(abs(t[ix]-t[j])>.20)[:neighbors]
        if len(keep)<.85*neighbors:continue
        ix=ix[keep]
        grid=pixels[ix]-pixels[j]
        smooth=max(.20,dist[a,keep[-1]]*.60)
        T,R,C=(grid/smooth).T
        basis=[np.ones(len(T)),T,R,C,T*T,R*R,C*C,R*C,R*T,C*T]
        if degree==3:basis.extend((R**3,R*R*C,R*C*C,R*R*T,R*T*T,C*T*T,T**3))
        X=np.column_stack(basis)
        Y=f[ix]
        kernel=np.exp(-.5*(T*T+R*R+C*C))
        ridge=np.r_[0.,np.repeat(3.e-7,3),np.repeat(2.e-5,6),np.repeat(5.e-4,len(basis)-10)]
        penalty=np.diag(ridge*kernel.sum())
        w=kernel.copy()
        for _ in range(4):
            XC=X.T*w
            inv=XC@X+penalty
            beta=solve(inv,XC@Y,assume_a='pos',check_finite=False)
            resid=Y-X@beta
            sigma=max(75.,mad(resid))
            w=kernel/(1.+(resid/(3.7*sigma))**4)
        weights=solve(inv,XC,assume_a='pos',check_finite=False)[0]
        neff[j]=1./np.sum(weights**2)
        sc[j]=sigma
        base[j]=beta[0]
        out[j]=(f[j]-beta[0])/(1.+beta[0]*1.e-6)
    return out,neff,sc,base


def knots(x,lo,hi,n=8,degree=3):
    grid=np.linspace(lo,hi,n+1)
    ts=np.r_[np.repeat(lo,degree),grid,np.repeat(hi,degree)]
    return BSpline.design_matrix(np.clip(x,lo,hi),ts,degree).toarray()


def spline(x):
    # Time spline and detector spline interacting in a 12 d moving window.
    t=x.time.to_numpy();f=x.SAP.to_numpy()
    valid=x.keep.to_numpy()&np.isfinite(x[['x','y','SAP']]).all(axis=1).to_numpy()
    train=valid&outside(t)
    radius=6.
    fitted=np.full(len(t),np.nan)
    neigh=np.full(len(t),np.nan)
    for center in np.arange(t.min()+.75,t.max()+.75,1.5):
        loc=(abs(t-center)<=radius)&valid
        working=train[loc]
        if working.sum()<70:continue
        q=x.iloc[np.flatnonzero(loc)]
        a=q.time.to_numpy()-center
        roll=q.x.to_numpy()
        cross=q.y.to_numpy()
        u=knots(a,-radius,radius,n=14)
        lower,upper=np.quantile(roll[working],[0.,1.])
        v=knots(roll,lower,upper,n=11)[:,:-1]
        C=cross-np.polyval(np.polyfit(roll[working],cross[working],2),roll)
        C=C/max(mad(C[working]),.002)
        X=np.column_stack([u,v,v*(a/6)[:,None],v*C[:,None],C,C*C])
        penalty=np.diag(np.r_[np.full(u.shape[1],1.e-5),np.full(v.shape[1],2.e-5),
                                np.full(v.shape[1],.003),np.full(v.shape[1],.01),.001,.003])
        target=f[loc]
        weight=working.astype(float)
        for _ in range(5):
            M=(X.T*weight)@X+penalty
            A=solve(M,X.T*weight,assume_a='pos',check_finite=False)
            coeff=A@target
            resid=target-X@coeff
            weight=working/(1.+(resid/(4.*max(mad(resid[working]),75.)))**4)
        keep=(a>=-.75)&(a<.75)
        jj=np.flatnonzero(loc)[keep]
        fitted[jj]=(X@coeff)[keep]
        neigh[jj]=1./np.maximum(1.e-12,np.sum((X[keep]@A)**2,axis=1))
    return (f-fitted)/(1.+fitted*1.e-6),neigh,np.full(len(t),np.nan),fitted


def run_raw():
    rows=[];cad=[];noise=[]
    settings=[('wide',7.,.11,.026,100,2),('tight',3.2,.07,.018,80,2),('cubic',6.,.125,.025,135,3)]
    for c in (5,18):
        x,meta=data(c);x=x.copy()
        x['off_event']=outside(x.time.to_numpy())
        names=[]
        for label,*params in settings+[('spline',)]:
            arrays=surface(x,'SAP',*params)if label!='spline'else spline(x)
            for suffix,arr in zip(('','_neff','_sig','_model'),arrays):x[label+suffix]=arr
            names.append(label)
        for label in names+['FCOR','SFF','PDC']:
            k=x.keep&x.off_event&np.isfinite(x[label])
            t=x.time.to_numpy()[k];y=x[label].to_numpy()[k]
            p=prep(t,y)
            noise.append(dict(campaign=c,source=label,n=len(y),white=scale(t,y),
                              robust=mad(y),rms=np.std(y),rate5=np.mean(abs(p[1])>5.*p[2])))
        diagnostic(x,rows,cad,names)
    z=summaries(rows)
    save('sap_noise',noise);save('sap_rows',cad);save('sap_depths',rows);save('sap_summary',z)
    print(pd.DataFrame(noise)[['campaign','source','white','robust','rate5']].round(3).to_string(index=False))
    print(z[['source','model','n','depth','err','z','drop','weakest']].round(3).to_string(index=False))


if __name__=='__main__':
    verify()
    run_raw()
