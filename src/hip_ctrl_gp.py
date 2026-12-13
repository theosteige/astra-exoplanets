"""Wider time baseline checks at the same spacecraft exposure numbers.
Marginalize a separate linear mean and Matern-3/2 GP in each window.
The per-passage likelihood comparisons are conditional on the P40 template.
"""
from hip_control_stacks import *
from celerite2 import driver,terms,GaussianProcess
from scipy.special import logsumexp
A0=729.
def gram(t,y,h,err,amp,rho,dense=False):
    Y=np.array(np.c_[y,h,np.ones(len(y)),t],order='C')
    gp=GaussianProcess(terms.Matern32Term(sigma=amp,rho=rho))
    gp.compute(t,diag=err**2)
    if dense:
        C=gp.kernel.get_value(t[:,None]-t[None,:])+np.diag(err**2)
        G=Y.T@np.linalg.solve(C,Y)
        det=np.linalg.slogdet(C)[1]
    else:
        Z=np.empty_like(Y)
        driver.solve_lower(gp._t,gp._c,gp._U,gp._W,Y,Z)
        G=Z.T@(Z/gp._d[:,None])
        det=np.log(gp._d).sum()
    X=G[2:,2:]
    S=G[:2,:2]-G[:2,2:]@np.linalg.solve(X,G[2:,:2])
    return -.5*(det+np.linalg.slogdet(X)[1]+S[0,0]), -S[0,1],S[1,1]
def check(t,y,h,err):
    idx=np.linspace(0,len(y)-1,min(242,len(y))).astype(int)
    for a,r in [(3,.03),(450,2.1),(8500,.4)]:
        m0=gram(t[idx],y[idx],h[idx],err[idx],a,r,False)
        m1=gram(t[idx],y[idx],h[idx],err[idx],a,r,True)
        np.testing.assert_allclose(m0,m1,rtol=1.e-7,atol=1.e-9)
def fitgp(t,y,h,err,fine=False):
    ampl=np.geomspace(5,50000,33 if fine else 17)
    scales=np.geomspace(.023,3,17 if fine else 9)
    grid=[(a,r) for a in ampl for r in scales]
    G=np.array([gram(t,y,h,err,a,r) for a,r in grid])
    l0,b,c=G.T
    l1=l0+A0*b-.5*A0*A0*c
    w=1./(c+1./1500**2)
    lfree=l0+.5*b*b*w+.5*np.log(w/1500**2)
    wt=np.exp(lfree-logsumexp(lfree))
    dep=wt@(b*w)
    errdep=np.sqrt(wt@(w+(b*w-dep)**2))
    A,R=grid[l1.argmax()]
    a0,r0=grid[l0.argmax()]
    return dict(delta=logsumexp(l1)-logsumexp(l0),free=logsumexp(lfree)-logsumexp(l0),
                depth=dep,err=errdep,z=dep/errdep,a=A,r=R,a0=a0,r0=r0)
def rowsec(sec,tic,fast,field,pol,inputs,fine=False):
    cad,x,h=inputs
    d=readone(sec,tic,fast)
    i=np.searchsorted(d['CADENCENO'],cad)
    if len(d['CADENCENO'])==0:return
    i=np.clip(i,0,len(d['CADENCENO'])-1)
    f=d[field][i].astype(float)
    ok=(d['CADENCENO'][i]==cad)&valid(d['QUALITY'][i],sec,pol)&np.isfinite(f)&(f>0.)
    if ok.mean()<.64 or ok[h>.5].mean()<.5 or ok[abs(x)>.165].mean()<.5:return
    y=(f/np.median(f[ok&(abs(x)>.165)])-1.)*1e6
    sig=mad(np.diff(y[ok]))/np.sqrt(2.)
    if sig<30:return
    # Only clip isolated spikes, leave short / deep eclipses.
    spike=np.zeros(len(y),bool)
    spike[1:-1]=(abs(y[1:-1]-.5*(y[:-2]+y[2:]))>10*sig)&(abs(y[:-2]-y[2:])<3.*sig)&ok[:-2]&ok[2:]&(x[2:]-x[:-2]<.0032)
    ok&=~spike
    if fast:
        gid=(cad[ok]-cad.min())//6
        _,lab,cnt=np.unique(gid,return_inverse=True,return_counts=True)
        sel=cnt>=4
        t,y,g=(np.bincount(lab,weights=arr[ok])[sel]/cnt[sel] for arr in (x,y,h))
        mul=np.sqrt(6./cnt[sel])
    else:
        t,y,g=(arr[ok] for arr in (x,y,h));mul=np.ones_like(t)
    sc=mad(np.diff(y))/np.sqrt(2.)
    err=mul*sc
    if tic==HIP:check(t,y,g,err)
    res=fitgp(t,y,g,err,fine)
    return dict(sec=sec,tic=tic,fast=fast,field=field,policy=pol,fraction=ok.mean(),n=len(t),inside=(g>.5).sum(),dt1=t[0],dt2=t[-1],sig=sc,clip=spike.sum(),fine=fine,**res)
def run():
    rec=[]
    for fast in [False,True]:
        stars=pd.read_csv(COUT/('fast.csv' if fast else 'all4.csv'))
        for sec in (SEC[2:] if fast else SEC[1:]):
            field='SAP_FLUX' if sec==97 and not fast else 'PDCSAP_FLUX'
            pol='scattered' if sec==97 and not fast else 'clean'
            ref=cadence(sec,fast,field,pol,1.20 if fast else 2.40)
            for tic in [HIP]+stars.loc[stars.sector==sec,'tic'].tolist():
                s=rowsec(sec,tic,fast,field,pol,ref)
                if s is None:continue
                rec.append(s)
                if tic in [HIP,439466093] or abs(s['delta'])>7:
                    f=rowsec(sec,tic,fast,field,pol,ref,True)
                    rec.append(f)
                    print(sec,tic,'fast',fast,'n',s['n'],'ll',round(s['delta'],3),round(f['delta'],3),'z',round(f['z'],3),flush=True)
            pd.DataFrame(rec).to_csv(COUT/'control_gp.csv',index=False)
    summarize()
def summarize():
    a=pd.read_csv(COUT/'control_gp.csv')
    a=a[~a.fine]
    g=a.groupby(['fast','tic']).agg(n=('sec','size'),fixed=('delta','sum'),free=('free','sum'),min_delta=('delta','min'),min_z=('z','min'),max_z=('z','max')).reset_index()
    g.to_csv(COUT/'control_gp_stack.csv',index=False)
    for fast in [False,True]:
        for sec in (SEC[2:] if fast else SEC[1:]):
            m=a[(a.fast==fast)&(a.sec==sec)]
            ref=m[m.tic==HIP].iloc[0]
            other=m[m.tic!=HIP]
            print(fast,sec,len(other),'target',round(ref.delta,4),'max',round(other.delta.max(),4),'above',(other.delta>=ref.delta).sum(),'zmax',round(other.z.max(),2))
        m=g[(g.fast==fast)&(g.n==4-int(fast))]
        print(len(m),m.nlargest(4,'fixed').round(2).to_string(index=False))
if __name__=='__main__':run()
