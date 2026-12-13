"""Use the nearby similar color and brightness star as a PSF reference.

Differential experiment only. Second neighbor lies within a pixel of a source
near the reference star so this mostly measures the DIFFERENCE at that PA.
No physical prior on either star's flux is used.
"""
from tic425_lco_phot import *
from scipy.ndimage import gaussian_filter
from scipy.linalg import svd
def angular(rad,phi,m,d=2):
    knots=np.r_[np.repeat(3.95,4),np.arange(5.,14.5,d),np.repeat(14.7,4)]
    A=BSpline.design_matrix(rad,knots,3).toarray()
    C=np.column_stack([np.ones(len(rad))]+[h(phi*k)for k in range(1,m+1)for h in [np.cos,np.sin]])
    return (A[:,:,None]*C[:,None,:]).reshape(len(rad),-1)
def paired(a,b,deg=2,dx=0.,dy=0.,inj=None,angle=0.,include='both',noise=1.,outer=14.55):
    pa=a.image.copy();pb=b.image.copy()
    A=moment(pa,*a.pos);B=moment(pb,*b.pos)
    def norm(p,v):
        x,y,b,F=v;r=np.hypot(I-x,J-y)
        sky=np.median(p[r>15.5])
        F=(p-sky)[r<12].sum()
        PS=(p-sky)/F*np.clip((8.-r)/2.,0,1.)
        return x,y,sky,F,PS
    xa,ya,sa,fa,ha=norm(pa,A);xb,yb,sb,fb,hb=norm(pb,B)
    if inj is not None:
        for xx,yy,ppm in inj:
            pa+=fa*ppm*1.e-6*map_coordinates(ha,[J+R-yy,I+R-xx],order=3,mode='constant')
        xa,ya,sa,fa,ha=norm(pa,moment(pa,*a.pos))
    X=I-xa;Y=J-ya;r=np.hypot(X,Y);phi=np.arctan2(Y,X)
    sample=[Y+yb+R,X+xb+R]
    v=map_coordinates(pb,sample,mode='nearest',order=3)
    sd=np.sqrt((np.maximum(pa,.95*sa)+a.h['read']**2)/fa**2+(np.maximum(v,.95*sb)+b.h['read']**2)/fb**2)
    m=(r<outer)&(r>=(4.18 if deg>=0 else 0.))&np.isfinite(v+pa)
    y=((pa-sa)/fa-(v-sb)/fb)[m]/sd[m]
    ps=((pa-sa)/fa+(v-sb)/fb)*.5
    # Different PSF width and ellipticity, residual pointing, planar sky and flux ratio.
    buf=[ps,np.ones_like(ps),X,Y]
    for x0,y0 in [(1,0),(0,1),(2,0),(1,1),(0,2)]:
        buf.append(gaussian_filter(ps,.98,order=(y0,x0)))
    f0=np.column_stack([f[m]for f in buf])
    if deg>=0:
        basis=angular(r[m],phi[m],deg,2.25)
        basis=np.c_[basis,f0[:,[0,4,5,6,7,8]]]
    else:basis=f0
    W=basis/sd[m,None]
    U,S,V=svd(W/np.linalg.norm(W,axis=0),full_matrices=False)
    q=U[:,S>.00001]
    def residual(z):return z-q@(q.T@z)
    v=residual(y)
    def blob(dx,dy,ref=False):
        conv=map_coordinates(hb if ref else ha,[Y[m]+(yb if ref else ya)+R-dy,X[m]+(xb if ref else xa)+R-dx],order=3,mode='constant')
        return residual(conv*1.e-6/sd[m])
    sun=a.xy[[1,2]].copy()+np.array([dx,dy])
    ref=b.xy[122]
    if angle:
        c=np.cos(angle);s=np.sin(angle)
        sun=sun@np.array([[c,s],[-s,c]])
    L=[blob(*point)for point in sun]
    if include=='both':L.append(-blob(*ref,True))
    W=np.stack(L,axis=1)
    cov=np.linalg.inv(W.T@W);est=cov@(W.T@v)
    res=v-W@est;scat=np.sqrt(res@res/(len(res)-len(est)-q.shape[1]))
    return NS(val=est,err=np.sqrt(np.diag(cov)),scat=scat,rho=cov[1,-1]/np.sqrt(cov[-1,-1]*cov[1,1]),fa=fa,fb=fb,
        xy=sun,ref=ref,blob=blob,v=v,W=W,fitres=res,cov=cov)
def couples():
    ps=iter(patches())
    for a in ps:
        b=next(ps);assert a.h['id']==b.h['id']
        yield a,b
def fit_metrics():
    rows=[]
    for a,b in couples():
        for mode in [-1,0,1,2,3]:
            for include in ['net','both']:
                o=paired(a,b,mode,include=include)
                for j,src in enumerate([1,2,122][:len(o.val)]):
                    rows.append(dict(id=a.h['id'],inst=a.h['inst'],day=a.h['day'],seeing=a.h['seeing'],source=src,
                        mode=mode,include=include,scat=o.scat,flux=o.val[j],err=o.err[j],scale=o.fa/o.fb,rho=o.rho))
    d=pd.DataFrame(rows)
    d.to_csv(OUT/'diff.csv',index=False)
    z=d.groupby(['source','mode','include','inst','day']).apply(combine).reset_index()
    z.to_csv(OUT/'diff_groups.csv',index=False)
    print(z[z['mode']==2].round(1).to_string(index=False))
    print(d.groupby(['source','mode','include']).apply(combine).round(1).to_string())
def test_control(n=96):
    inj=[];rot=[]
    for a,b in couples():
        for mode in (1,2,3):
            o=paired(a,b,mode,include='both')
            for k,xy in enumerate(o.xy):
                for angle in np.linspace(0.,2.*np.pi,n,endpoint=False):
                    c=np.cos(angle);s=np.sin(angle)
                    xx,yy=xy@np.array([[c,s],[-s,c]])
                    dist=np.min(np.linalg.norm(np.vstack([o.xy,o.ref])-[xx,yy],axis=1))
                    if dist<.3:continue
                    v=o.blob(xx,yy);v=v-o.W@(o.cov@(o.W.T@v));f=v@o.fitres/(v@v);se=1/np.linalg.norm(v)
                    rot.append(dict(id=a.h['id'],inst=a.h['inst'],mode=mode,source=k+1,angle=round(angle,6),dist=dist,flux=f,err=se))
                for amount in [500.,1250.,2500.]:
                    for dx,dy in [(0.,0.),(.33,.33),(-.33,.33),(.33,-.33),(-.33,-.33)]:
                        z=paired(a,b,mode,inj=[(xy[0]+dx,xy[1]+dy,amount)],include='both')
                        inj.append(dict(id=a.h['id'],inst=a.h['inst'],mode=mode,source=k+1,amount=amount,dx=dx,dy=dy,gain=(z.val[k]-o.val[k])/amount,err=z.err[k]))
    d=pd.DataFrame(inj)
    d.to_csv(OUT/'diff_inject.csv',index=False)
    print(d.groupby(['mode','source']).gain.quantile([.02,.16,.5,.84,.98]).unstack().round(3))
    x=pd.DataFrame(rot)
    x.to_csv(OUT/'diff_rotate.csv',index=False)
    f=x[x.dist>3.5].groupby(['source','mode','angle']).apply(combine).reset_index()
    f.to_csv(OUT/'diff_rot_groups.csv',index=False)
    print(f.groupby(['source','mode']).f.agg(['min','median','max','std']).round(1))
if __name__=='__main__':
    for a in sys.argv[1:]:dict(fit=fit_metrics,test=test_control)[a]()
