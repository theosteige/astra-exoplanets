"""Empirical Sky Mapper wings and empirical unit-flux response of the core.

The two central along-scan columns are independent primary nuisance data.
Predict the off-core image using only those columns and catalog metadata.
Estimate sky through a fit to the outermost two columns on each end.
All reference coefficients use stars in the original training split with
an additional deterministic source-level holdback.
"""
from epic211_sky import *
from scipy.special import ndtr
from scipy.optimize import least_squares
from scipy.linalg import solve
from functools import lru_cache
import time
PIX=np.arange(20.)
IX=np.r_[2:9,11:18]
XT=PIX-9.5
FIT=[0,1,18,19]
AL=XT[IX].repeat(3)
AC=np.tile([-1.,0.,1.],len(IX))
def clean(d,g):
    x,y=coordinates(d,g)
    # Sky Mapper uses a permanent gate. Bit 9 is present in all the
    # nominal SM transits in the training sample. No AF-IPD cut here.
    good=finite(d)&(d['gate']==12)&(d['cp']==512)&(d['ca']==64)
    good&=(abs(x-9.5)<.55)&(abs(y-1)<.60)
    good&=(d['det']>=0)&(d['det']<14)
    return d[good],x[good],y[good]
def image_inputs(im):
    # Estimate a background slope from the two opposing ends without
    # co-opting the potential signal at intermediate separations.
    first=np.median(im[:,0:2].reshape(len(im),-1),axis=1)
    last=np.median(im[:,18:20].reshape(len(im),-1),axis=1)
    sky=.5*(first+last)
    slope=(last-first)/18.
    y=im-sky[:,None,None]-slope[:,None,None]*XT[None,:,None]
    core=y[:,9:11,:]
    scale=np.maximum(1.,core.sum(axis=(1,2)))
    feat=core/scale[:,None,None]
    return y,scale,feat,sky
def matrix(d,g,x,y,F,peak,sky,mode='full',col=None):
    ix=g.index.get_indexer(d['sid'])
    assert ix.min()>=0
    nu=np.clip(g.nu_eff_used_in_astrometry.to_numpy()[ix] if col is None else np.full(len(ix),col),1.23,1.60)
    nu=(nu-1.50)/.09
    # Observed central columns encode the small residual offset of the
    # primary from the predicted LPC. They may respond to a secondary.
    a=np.clip((x-9.5)/.22,-1.9,1.9)
    b=np.clip((y-1.)/.22,-2.5,2.5)
    t=np.clip((peak[:,1,:].sum(axis=1)-.5)/.30,-1.75,1.75)
    v=np.clip((peak[:,:,2]-peak[:,:,0]).sum(axis=1)/.17,-2.5,2.5)
    m=np.clip(np.log(F/50000.),-1.1,1.6)
    f1=np.clip((peak[:,:,2]+peak[:,:,0]).sum(axis=1)/.12-1.,-1.,2.)
    f2=np.clip(((peak[:,1,2]-peak[:,1,0])-(peak[:,0,2]-peak[:,0,0]))/.12,-2.,2.)
    t0=(dates(d)-1342.53)/920.
    one=np.ones(len(x))
    feats=[one,a,b,t,v,nu,m,t0,nu**2,t*t,v*v,t*v,a*a,b*b,a*b,a*t,b*v,
           t**3,v**3,t*t*v,v*v*t,t*nu,v*nu,t*m,v*m,m*m,nu*m,t*t*nu,
           f1,f2,f1*t,f1*v,f2*t,f2*v,f1*nu,t0*t,t0*v,sky/np.maximum(F,20000.)*100.]
    group=np.eye(14)[d['det']]
    sub=np.eye(10)[np.clip(((dates(d)-START)/194).astype(int),0,9)]
    blocks=[np.column_stack(feats),group,sub,group*t[:,None],group*v[:,None],group*nu[:,None]]
    if mode=='full':
        for k in [t0,f1,f2,m,a,b,t*t,v*v,t*v,t*nu,v*nu]:blocks.append(group*k[:,None])
        for k in [t,v,nu,f1]:blocks.append(sub*k[:,None])
    return np.column_stack(blocks)
def center(im):return im[:,IX,:].reshape(len(im),-1)
def inputs(d,g,x,y,mode='full',raw=None,col=None):
    im=d['image'].astype(float)if raw is None else raw
    z,scale,peak,sky=image_inputs(im)
    p=matrix(d,g,x,y,scale,peak,sky,mode,col)
    return p,center(z),scale,sky
def solve_coef(A,B,w,lam=10.):
    a=A*np.sqrt(w[:,None])
    k=a.T@a
    k.flat[::len(k)+1]+=lam;k[0,0]-=.99*lam
    return solve(k,a.T@(B*np.sqrt(w[:,None])),assume_a='pos',check_finite=False)
def hold(d):return internal(d['sid'])
def sigma(mu,scale,sky):
    # Photon noise plus an empirical estimate of the excess variance
    # of the per-window background and primary subtraction.
    return np.sqrt(25.**2+2.0*np.maximum(sky[:,None],0.)+np.maximum(mu,0.)+
        (.035*np.abs(mu))**2+(.00023*scale[:,None])**2)
def train(mode='full'):
    check()
    raw,g=data('train')
    a,x,y=clean(raw,g)
    ok=~hold(a)
    d=a[ok]
    p,w,flux,bg=inputs(d,g,x[ok],y[ok],mode)
    gt=g.phot_g_mean_mag.to_numpy()[g.index.get_indexer(d['sid'])]
    ratio=flux/47532.*10**(.4*(gt-15.))
    weight=((ratio>.78)&(ratio<1.20)&(bg<500))*(np.clip(flux/75000.,.25,1.5))
    W=w/flux[:,None]
    delta=None
    for j in range(4):
        z=W if j==0 else pred+np.clip(delta,-5.,5.)*err/flux[:,None]
        coef=solve_coef(p,z,weight)
        pred=p@coef
        err=sigma(pred*flux[:,None],flux,bg)
        delta=(w-pred*flux[:,None])/err
        print(mode,'fit',j,np.round(np.percentile(np.abs(delta),[50,90,99,99.9]),4),flush=True)
    adj=1.4826*np.median(np.abs(delta-np.median(delta,axis=0)),axis=0)
    adj=np.clip(adj,.70,10.)
    print('scale range',adj.min(),adj.max(),flush=True)
    np.savez_compressed(STORAGE/(mode+'_psf.npz'),coef=coef,adj=adj)
    checkset=hold(a)
    sel=a[checkset]
    xx,yy=x[checkset],y[checkset]
    P,u,f,b=inputs(sel,g,xx,yy,mode)
    model=(P@coef)*f[:,None]
    sd=sigma(model,f,b)*adj
    norm=(u-model)/sd
    print('cross-check',len(sel),len(np.unique(sel['sid'])),np.round(np.percentile(np.abs(norm),[50,90,99,99.9]),4),flush=True)
    rows=[]
    for j in range(norm.shape[1]):
        n=norm[:,j]
        rows.append(dict(al=AL[j],ac=AC[j],median=np.median(n),scale=1.4826*np.median(abs(n-np.median(n))),
            mean_clip=np.mean(np.clip(n,-6.,6.)),p01=np.quantile(n,.01),p99=np.quantile(n,.99),
            rises=(n>5.).sum(),falls=(n< -5.).sum(),n=len(n)))
    pd.DataFrame(rows).to_csv(BASE/(mode+'_training.csv'),index=False)
@lru_cache(None)
def model(mode):
    frozen=BASE/(mode+'_psf.npz')
    name=frozen if frozen.exists() else STORAGE/frozen.name
    with np.load(name)as tmp:return tmp['coef'],tmp['adj']
def residual(d,g,x,y,mode='full',raw=None,col=None):
    p,w,f,b=inputs(d,g,x,y,mode,raw,col)
    a,adj=model(mode);mu=(p@a)*f[:,None]
    u=w-mu
    s=sigma(mu,f,b)*adj
    return u,s,f
def slab(z,width):
    return ndtr((z+.5)/width)-ndtr((z-.5)/width)
def core_kernel(p,x,y,al=np.arange(20.),ac=np.arange(3.)):
    # Mixture of a compact core with diffuse optics and charge-transfer wings.
    xa,xb,sa,sb,f,wa,wb=p
    ax=al[None,:]-x[:,None]-xa
    bx=ac[None,:]-y[:,None]-xb
    return (1-f)*slab(ax,sa)[:,:,None]*slab(bx,sb)[:,None,:]+f*slab(ax,wa)[:,:,None]*slab(bx,wb)[:,None,:]
def kernel():
    raw,g=data('train');d,x,y=clean(raw,g)
    z,F,pe,bg=image_inputs(d['image'].astype(float))
    rawflux=np.maximum(F,z[:,4:16].sum(axis=(1,2)))
    ratio=rawflux/F
    im=z/rawflux[:,None,None]
    cut=~hold(d)&(ratio<1.35)&(ratio>1.01)&(F>2.e4)&(F<250000.)
    use=np.flatnonzero(cut)
    use=np.random.default_rng(210712).choice(use,min(5200,len(use)),replace=False)
    al=np.arange(7.,13.)
    def loss(p):
        err=core_kernel(p,x[use],y[use],al)-im[use,7:13,:]
        scale=1./(0.005+.08*np.abs(im[use,7:13,:]))
        return np.ravel(err*scale)
    r=least_squares(loss,[-.02,.05,.23,.23,.13,1.2,.6],loss='soft_l1',f_scale=1.,bounds=(
        [-.16,-.16,.11,.11,.01,.40,.25],[.16,.16,.50,.6,.4,4.,3.]),max_nfev=60)
    assert r.success and np.isfinite(r.x).all()
    ok=hold(d)
    v=core_kernel(r.x,x[ok],y[ok],al)
    est=v[:,2:4].sum(axis=(1,2))
    rr=ratio[ok]*est
    print('response',np.round(r.x,5),np.percentile(rr,[2,16,50,84,98]).round(4),flush=True)
    test=np.quantile(abs(v-im[ok,7:13,:]),[.5,.95],axis=0)
    h=dict(params=r.x.tolist(),ratio=np.percentile(rr,[2,16,50,84,98]).tolist(),
        n_test=int(ok.sum()),n_train=len(use),median_absolute=test[0].tolist(),p95_absolute=test[1].tolist())
    (BASE/'response.json').write_text(json.dumps(h,indent=2)+'\n')
if __name__=='__main__':
    for s in sys.argv[1:] or ('full','simple','core'):
        if s=='core':kernel()
        else:train(s)
