"""Empirical zs-band companions with sky-angle nulls.

Fit the halo of each bright star with a low-rank angular expansion times
smooth radial functions in a detector annulus. Include the two known
Gaia sky positions simultaneously. Use rotations of the identical geometry
to test sensitivity to noncircular PSF structure. No companion is required
to have positive fitted brightness.
"""
from tic425_sights import *
from scipy.interpolate import BSpline
from scipy.ndimage import map_coordinates
from scipy.linalg import qr
def patches():
    for f in sorted(F.glob('*_images.npz')):
        h=json.loads(f.with_suffix('.json').read_text())
        assert sha(f.read_bytes())==h['extracted']
        with np.load(f)as z:
            xy=np.c_[z['dx'],z['dy']]
            for j in range(2):
                yield NS(f=f,h=h,j=j,image=z['im'][j].astype(float),xy=xy-xy[h['select'][j]],pos=z['centers'][j])
def pattern(z,mode=2,shift=0.,shim=0.):
    p=z.image;cx,cy,b,flux=moment(p,*z.pos)
    X=I-cx;Y=J-cy
    r=np.hypot(X,Y);a=np.arctan2(Y,X)
    # Count aperture gives the normalization. A small taper suppresses
    # far-away fluctuations in the copy of this star used as a PSF model.
    F=np.sum((p-b)[r<12.0]);assert F>2.e5
    template=(p-b)/F*np.clip((8.-r)/2.5,0.,1.)
    full=(r>4.75)&(r<14.4)&np.isfinite(p)
    def column(dx,dy):
        return map_coordinates(template,[J[full]+R-dy,I[full]+R-dx],order=3,mode='constant')
    D=np.linalg.norm(z.xy,axis=1)
    main=np.where((D>4.)&(D<12.))[0]
    assert list(main)==([1,2] if z.j==0 else [122])
    psky=z.xy[main].copy()
    psky[:,0]+=shift;psky[:,1]+=shim
    # Use the same sky position angles as the target on the comparison star.
    check=z.xy[[1,2]]-z.xy[0]
    low,high=4.70,14.45
    knots=np.r_[np.repeat(low,4),np.arange(5.6,14.,1.45),np.repeat(high,4)]
    A=BSpline.design_matrix(r[full],knots,3).toarray()
    C=np.column_stack([np.ones(full.sum())]+[h(a[full]*m) for m in range(1,mode+1)for h in [np.cos,np.sin]])
    basis=(A[:,:,None]*C[:,None,:]).reshape(full.sum(),-1)
    e=np.sqrt(np.maximum(p[full],.9*b)+z.h['read']**2)
    y=p[full]/e
    Q=np.linalg.qr(basis/e[:,None],mode='reduced')[0]
    def residual(X):return X-Q@(Q.T@X)
    def profiles(xy):return residual(np.column_stack([column(dx,dy)for dx,dy in xy])/e[:,None])*F*1.e-6
    v=residual(y);U=profiles(psky)
    def fit(U,y):
        cov=np.linalg.inv(U.T@U);w=cov@U.T
        val=w@y;dr=y-U@val;scat=np.sqrt(dr@dr/(len(v)-len(val)-len(Q.T)))
        return val,np.sqrt(np.diag(cov)),dr,scat,w
    val,err,res,scat,w=fit(U,v)
    # Inject a second copy, incl. real PSF wings, in a direct pixel operation for
    # linear recovery. Separate end-to-end injections refit centers below.
    return NS(z=z,p=p,template=template,x=cx,y=cy,F=F,b=b,full=full,Q=Q,profiles=profiles,v=v,U=U,
        psky=psky,check=check,flux=val,err=err,res=res,scat=scat,fit=fit)
def stats(o,angle):
    c=np.cos(angle);s=np.sin(angle)
    xy=o.check@np.array([[c,s],[-s,c]])
    d=np.linalg.norm(xy[:,None,:]-o.psky[None,:,:],axis=2).min(axis=1)
    V=o.profiles(xy)
    V=V-o.U@np.linalg.lstsq(o.U,V,rcond=None)[0]
    a,err,r,scat,w=o.fit(V,o.res)
    return a,err,d
def summary(alln=96):
    rot=[];rec=[];positions=[]
    for z in patches():
        if z.j>0 and np.max(z.image)>.95*z.h['sat']:continue
        for mode in [1,2,3]:
            o=pattern(z,mode)
            meta=dict(id=z.h['id'],day=z.h['day'],inst=z.h['inst'],j=z.j,mode=mode,seeing=z.h['seeing'],air=z.h['air'])
            for k,(f,e)in enumerate(zip(o.flux,o.err)):
                rec.append(dict(**meta,source=[1,2][k]if z.j==0 else 122,flux=f,err=e,z=f/e,scat=o.scat,sky=o.b,F=o.F,peak=np.nanmax(z.image),xc=o.x,yc=o.y))
            if mode==2:
                for l in range(alln):
                    if not l and not z.j:continue
                    try:a,err,d=stats(o,2.*np.pi*l/alln)
                    except np.linalg.LinAlgError:continue
                    for k in range(2):rot.append(dict(**meta,l=l,source=k+1,flux=a[k],err=err[k],z=a[k]/err[k],dist=d[k],near=min(d)))
                for shift in [-.43,0.,.43]:
                    for shim in [-.43,0.,.43]:
                        if z.j:continue
                        t=pattern(z,mode,shift,shim)
                        for k in range(2):positions.append(dict(**meta,shift=shift,shim=shim,source=k+1,flux=t.flux[k],err=t.err[k]))
    for name,d in [('phot',rec),('angles',rot),('offset',positions)]:pd.DataFrame(d).to_csv(OUT/f'{name}.csv',index=False)
def combine(z):
    a=z.flux.to_numpy();w=z.err.to_numpy()**-2
    f=w@a/w.sum();se=w.sum()**-.5
    return pd.Series(dict(n=len(a),f=f,se=se,scale=np.sqrt((a-f)**2@w/max(1,len(a)-1)),median=np.median(a),rms=a.std()))
def tables():
    def read(n):return pd.read_csv(OUT/f'{n}.csv')
    d=read('phot');r=read('angles');p=read('offset')
    for cols,z,name in [(['source','mode'],d,'model'),(['source','day','inst'],d[d['mode']==2],'night'),(['source','shift','shim'],p,'off'),(['source','j','l'],r[(r.near>3)&(r.err<1200)],'rotate')]:
        x=z.groupby(cols).apply(combine).reset_index()
        x.to_csv(OUT/f'{name}_means.csv',index=False)
        if name in ['model','night']:print(x.round(1).to_string(index=False))
        if name in ['off','rotate']:print(x.groupby(['source']+(['j']if 'j'in x else [])).f.agg(['count','mean','min','max','std']).round(1).to_string())
if __name__=='__main__':
    for arg in sys.argv[1:]:dict(phot=summary,table=tables)[arg]()
