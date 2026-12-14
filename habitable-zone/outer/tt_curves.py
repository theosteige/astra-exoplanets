"""Photometric timing likelihoods for already opened discovery-only transits.
Use exact piecewise-linear trapezoid projections onto independent local baselines.
"""
from tt_fetch import *
from types import SimpleNamespace as NS
CODE='18942328e357e6df79cdfdddc9af284404966e87ba6dc61501bfa849e42be776'
def robust(v):return 1.4826022185*np.median(abs(v-np.median(v)))
def block(t,y,r,noise,raw_noise,depth,lim,tc,span):
    use=abs(t-tc)<span;xx=t[use];p=y[use];s=r[use];x=(xx-tc)/lim
    good=np.isfinite(p+s+x)
    if good.sum()<25 or min(sum(x<-.9),sum(x>.9))<5:return
    # Simple symmetric clipping of isolated deviations. Deliberately protect
    # large transits of high-S/N companions from outlier clipping.
    for arr,scale in [(p,noise),(s,raw_noise)]:
        j=np.flatnonzero(good);u=arr[j]
        med=np.median(np.stack([np.roll(u,k)for k in [-2,-1,0,1,2]]),axis=0)
        out=abs(u-med)>max(7.*scale,1.75*depth);out[:2]=out[-2:]=False;good[j[out]]=False
    x=x[good]
    if len(x)<25:return
    p,s=p[good],s[good];mat=np.column_stack([np.ones_like(x),x,x*x])
    C=np.linalg.inv(mat.T@mat);C1=np.linalg.inv(mat[:,:2].T@mat[:,:2])
    # Estimate edge-noise at between 2 and 10 min. Ingress is a source
    # of variation, so measure local variance away from the predicted center.
    def standardize(u,base):
        u=u-np.median(u);res=u-mat@(C@(mat.T@u));test=abs(x)>1.08
        sel=test[:-1]&test[1:]&(np.diff(x)*lim<=2.15)
        v=robust(np.diff(res)[sel])/math.sqrt(2.)if sum(sel)>10 else base
        sig=max(base*.80,v,1.)
        short=np.flatnonzero(test[:-4]&test[4:]&((x[4:]-x[:-4])*lim<=8.8))
        if len(short)>=12:
            z=robust(sum(res[short+i]for i in range(5)))/math.sqrt(5.)
            sig=max(sig,min(z,3.*sig))
        return u,sig,res
    p,sp,rp=standardize(p,noise);s,ss,rs=standardize(s,raw_noise)
    ra=p-mat[:,:2]@(C1@(mat[:,:2].T@p))
    vals=np.column_stack([x,x*x,x*x*x,rp,rp*x,rs,rs*x,ra,ra*x])
    return NS(x=x,p=p,s=s,mp=C,ma=C1,sp=sp,ss=ss,lim=lim,sum=np.vstack([np.zeros(9),np.cumsum(vals,axis=0)]))
def project(b,sh,wid,ing):
    # sh, wid and ing are in minutes. Profile widths are FWHM.
    x=b.x;cc=sh/b.lim;h=wid/b.lim;k=ing/b.lim
    l=cc-(h+k)/2.;r=cc+(h+k)/2.
    a,c,d,e=np.searchsorted(x,[l,l+k,r-k,r])
    u=b.sum;L=(u[c]-u[a]).T;M=(u[d]-u[c]).T;R=(u[e]-u[d]).T
    q=(L[0]-l*(c-a)+r*(e-d)-R[0])/k+d-c
    qx=(L[1]-l*L[0]+r*R[0]-R[1])/k+M[0]
    qxx=(L[2]-l*L[1]+r*R[1]-R[2])/k+M[1]
    qq=(L[1]-2.*l*L[0]+l*l*(c-a)+r*r*(e-d)-2.*r*R[0]+R[1])/(k*k)+d-c
    def cross(i):return (-L[i+1]+l*L[i]-r*R[i]+R[i+1])/k-M[i]
    X=np.array([q,qx,qxx]);ww=qq-np.sum((b.mp@X)*X,axis=0)
    wa=qq-np.sum((b.ma@X[:2])*X[:2],axis=0)
    n0,n1,n2,n3=np.searchsorted(x,[cc-1.68*h,cc-.60*h,cc+.60*h,cc+1.68*h])
    n=np.searchsorted(x,cc+.5*h)-np.searchsorted(x,cc-.5*h)
    ok=(n>=.62*wid/2.)&(n1-n0>=.48*wid/2.)&(n3-n2>=.48*wid/2.)&(ww>.13*wid/2.)&(wa>0.)
    return np.array([cross(3)/b.sp**2,ww/b.sp**2,cross(5)/b.ss**2,ww/b.ss**2,cross(7)/b.sp**2,wa/b.sp**2])*ok
def model_grid(row):
    p,h,d=[float(row[q])for q in ['period','hours','depth_ppm']]
    lim=h*60.;f=float(np.clip(math.sqrt(d*1.e-6)*1.45+.028,.065,.32))
    extent=min(max(28.,.77*lim),p*1440.*.28,165.)
    n=math.ceil(extent/.72);axis=np.linspace(-extent,extent,n*2+1)
    pairs=[(.68,.28),(.79,max(f,.17)),(.90,f),(1.0,f),(1.09,max(f,.12)),(.93,.37)]
    hh=np.array([u*lim for u,v in pairs]);tau=np.array([math.hypot(v*a,2.)for a,(u,v)in zip(hh,pairs)])
    return NS(h0=lim,axis=axis,widths=hh,ing=tau,flat=np.tile(axis,len(hh)),wf=np.repeat(hh,len(axis)),kf=np.repeat(tau,len(axis)))
def events(row,sectors,others):
    p,e,d=[float(row[q])for q in ['period','epoch_bjd','depth_ppm']];e-=2457000.
    g=model_grid(row)
    span=min(max(2.95*g.h0,2.25*g.h0+g.axis[-1]),.476*p*1440.)
    records=[]
    for sec,t,f,sap,crowd in sectors:
        if len(t)<100:continue
        valid=np.isfinite(t+f+sap)&(f>0.)&(sap>0.)
        for q in others:
            if q['id']==row['id']:continue
            po=float(q['period']);to=float(q['epoch_bjd'])-2457000.;h=float(q['hours'])
            if abs(po/p-1.)<.004:continue
            valid&=abs((t-to+po*.5)%po-.5*po)>=.72*h/24.
        if valid.sum()<50:continue
        tt=t[valid];a=f[valid].astype(float);b=sap[valid].astype(float)
        yy=1.e6*(a/np.median(a)-1.);ss=1.e6*(b/np.median(b)-1.)/max(.1,min(float(crowd),1.))
        sel=np.diff(tt)<2.15/1440.
        if sum(sel)<15:continue
        p0=max(1.,robust(np.diff(yy)[sel])/math.sqrt(2.));s0=max(1.,robust(np.diff(ss)[sel])/math.sqrt(2.))
        n0=math.ceil((tt[0]-e)/p);n1=math.floor((tt[-1]-e)/p)
        for cycle in range(n0,n1+1):
            tc=e+p*cycle
            i,j=np.searchsorted(tt,[tc-span/1440.,tc+span/1440.])
            if j-i<28:continue
            b0=block((tt[i:j]-tc)*1440.,yy[i:j],ss[i:j],p0,s0,d,g.h0,0.,span)
            if b0 is None:continue
            mat=project(b0,g.flat,g.wf,g.kf).reshape(6,len(g.widths),len(g.axis))
            if np.count_nonzero(mat[1])<10:continue
            records.append(NS(sec=sec,cycle=cycle,tc=tc+2457000.,span=span,mat=mat,p0=p0,s0=s0,sp=b0.sp,ss=b0.ss,n=len(b0.x)))
    unique={}
    for v in records:
        if v.cycle not in unique or v.mat[1].max()>unique[v.cycle].mat[1].max():unique[v.cycle]=v
    return g,sorted(unique.values(),key=lambda v:v.cycle)
def selfcheck():
    rng=np.random.default_rng(102728)
    t=np.arange(-330,330.,2.)+.0004*rng.normal(size=330);nom=100.;p=rng.normal(0.,300.,len(t))+.022*t*t
    s=2*p+300.;b=block(t,p,s,300.,600.,2000.,nom,0.,328.)
    sh=np.linspace(-72.,72.,37);h=np.linspace(72.,105.,len(sh));k=np.linspace(6.,22.,len(sh))
    result=project(b,sh,h,k)
    for i in range(len(sh)):
        q=np.clip(.5+(.5*h[i]-abs(b.x*nom-sh[i]))/k[i],0,1.)
        for j,v,sig,order in [(0,b.p,b.sp,2),(2,b.s,b.ss,2),(4,b.p,b.sp,1)]:
            A=np.column_stack([b.x**m for m in range(order+1)]+[-q]);C=np.linalg.inv(A.T@A)
            dd=(C@(A.T@v))[-1];w=1./(sig**2*C[-1,-1])
            np.testing.assert_allclose(result[j:j+2,i],[dd*w,w],rtol=1.e-8,atol=1.e-12)
    print('verified 111 independent direct regressions')
if __name__=='__main__':selfcheck()
