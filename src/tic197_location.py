"""Spatial hypothesis checks on the TIC 197591675 / 197591673 pair.

Only one image stream per independent event. A transit loss is positive in ppm
of the brighter star A, independent of which star lost the photons. Compare
with expected PRFs after taking out flat or sloping sky. The decision score
is a diagnostic, NOT evidence or a chi-square reference statistic. In
particular each correlated image covariance is estimated from limited data.
"""
from tic197_scene import *
from dataclasses import dataclass
from scipy.linalg import solve
from scipy.optimize import minimize
from scipy.special import ndtr
@lru_cache(6)
def data(s):
    k=tapet(s);d=load(s,k);t=match(s,k,d)
    return SimpleNamespace(sec=s,k=k,d=d,t=t,tc=E+P*ALL[s],exp=float(d['exposure']))
@lru_cache(36)
def ref0(s,dm=0.,rate='default'):
    k=tapet(s)
    return scene(s,reference(s,k),k,dm=dm,rate=rate)
def image(s,span=.65,tc=None,radius=4.,mode='motion',cov='mix',block=20.,plane=False,
          dm=0.,rate='default',dur=D,pure=False,alt=None):
    a=data(s);d=a.d;tc=a.tc if tc is None else tc
    ok=(abs(a.t-tc)<span)&(d['QUALITY']==0)
    if tc!=a.tc:ok&=abs(a.t-a.tc)>.65*D
    ids=np.flatnonzero(ok)
    if len(ids)<12:return
    ids=min(np.split(ids,np.flatnonzero(np.diff(a.t[ids])>.17)+1),key=lambda i:min(abs(a.t[i]-tc)))
    x=a.t[ids]-tc
    n=len(x)
    if n<12 or (abs(x)<dur*.5).sum()<.55*dur/a.exp or min(-min(x),max(x))<min(.25,span*.85):return
    r=ref0(s,dm=dm,rate=rate) if alt is None else alt
    f=d['FLUX'][ids].astype(float).reshape(n,-1)
    sig=d['FLUX_ERR'][ids].astype(float).reshape(n,-1)
    h=(np.hypot(r.x,r.y)<radius)&np.isfinite(f+sig).all(0)
    f=f[:,h];sig=sig[:,h]
    m=np.c_[d['POS_CORR1'][ids],d['POS_CORR2'][ids]].astype(float)
    B=np.c_[np.ones_like(x),x]
    if mode!='raw' and a.k=='tp':
        for l in m.T:
            miss=~np.isfinite(l);l[miss]=np.interp(x[miss],x[~miss],l[~miss])
        m-=np.mean(m,axis=0)
        B=np.c_[B,m]
    if mode in ('curve','quad','cross'):B=np.c_[B,x*x]
    if mode=='cross' and a.k=='tp':B=np.c_[B,m*m,np.prod(m,axis=1)]
    if mode in ('sky','curve'):
        if a.k=='tp':
            bkg=d['FLUX_BKG'][ids].reshape(n,-1).mean(1)
        else:
            f0=d['FLUX'][ids].reshape(n,-1)[:,np.hypot(r.x,r.y)>5.]
            bkg=np.median(f0,1)
        if np.isfinite(bkg).all():B=np.c_[B,bkg-bkg.mean()]
    g=template(x,dur,a.exp)
    X=np.c_[B,-g]
    L=np.linalg.pinv(X);coef=L@f;R=f-X@coef
    scale=1.e6/r.fm[0]
    loss=coef[-1]*scale
    w=L[-1]*scale
    # Residuals scaled by leverage correction HC2
    Z=R*(w/np.sqrt(np.maximum(.1,1.-(X*L.T).sum(1))))[:,None]
    ind=np.floor(x*1440./block+.5).astype(int)
    hits=np.zeros((ind.max()-ind.min()+1,h.sum()))
    np.add.at(hits,ind-ind.min(),Z)
    white=np.sum((sig*w[:,None])**2,axis=0)
    diag=np.diag(white)
    C0=Z.T@Z
    C1=hits.T@hits
    # A second estimator fits its spatial weights to neighboring cadences
    # outside the transit and downweights motion using the photon noise floor.
    if cov.startswith('outside'):
        good=abs(x)>max(.084,.625*dur)
        rr=f[good]-B[good]@np.linalg.lstsq(B[good],f[good],rcond=None)[0]
        ww=np.sum(w*w)
        Co=rr.T@rr*(ww/(good.sum()-B.shape[1]))
        C={'outside':Co*.73+diag*.27,'outsidehigh':Co*.95+diag*.05,'outsidelow':Co*.3+diag*.7}[cov]
    else:C={'white':diag,'iid':C0*.83+diag*.17,'mix':C0*.41+diag*.18+C1*.41,
       'red':C1*.75+diag*.25,'conservative':C0*.16+C1*.56+.28*np.diag(np.maximum.reduce([np.diag(C0),np.diag(C1),white]))}[cov]
    W=pinvh(C,rtol=1.e-9)
    sky=np.ones((sum(h),1))
    if plane:sky=np.c_[sky,r.x[h],r.y[h]]
    Q=W@sky
    W-=Q@np.linalg.solve(sky.T@Q,Q.T)
    def prf(e,n,exact=False):
        # Adjust to the local empirical core if using the calibrated hypothesis
        dx,dy=np.linalg.solve(r.T,np.array(np.broadcast_arrays(e,n)).reshape(2,-1))
        z=r.prf(r.x[h][None]-dx[:,None],r.y[h][None]-dy[:,None])
        if not (exact or pure):
            z+=r.resid[h][None]/sum(r.fm[:2])
        return z
    ab=r.cat[['east','north']].to_numpy()
    return SimpleNamespace(sec=s,tc=tc,loss=loss,C=C,W=W,h=h,white=white,hits=hits,r=r,
      prf=prf,ab=ab,stars=prf(*ab.T),n=n,x=x,g=g,sig=sig,sd=np.sqrt(np.diag(C)),X=X)
def mm(frame,q):
    u=q@frame.W
    return u@frame.loss,np.einsum('ij,ij->i',u,q)
def scores(frames,kind='pair',e=None,n=None,variable=False):
    a=b=sep=0.
    for f in frames:
        q=f.stars if kind=='pair' else f.prf(e,n)
        x,y=mm(f,q)
        a=a+x;b=b+y;sep=sep+np.maximum(x,0.)**2/np.maximum(y,1.e-20)
    z=a/np.sqrt(np.maximum(b,1.e-20))
    if variable:z=np.sqrt(sep)
    return z,a/np.maximum(b,1.e-20),1./np.sqrt(np.maximum(b,1.e-20))
def summary(frames,tag='base',var=False,quick=False,extent=24.,step=.5):
    z,d,s=scores(frames,variable=var)
    ss=.5*np.maximum(z,0.)**2
    info=dict(tag=tag,n=len(frames),A=d[0],Ae=s[0],B=d[1],Be=s[1],zA=z[0],zB=z[1],score=ss[0]-ss[1])
    if quick:return info
    ticks=np.arange(-extent,extent+.25*step,step)
    xx,yy=np.meshgrid(ticks,ticks);e=xx.ravel();n=yy.ravel()
    zn,dn,sn=scores(frames,'grid',e,n,var);i=np.argmax(zn)
    if tag in ('base','raw','pure','ffi','tp','quad')or tag.startswith('single'):
        np.savez_compressed(DIR/f'{tag}_sky.npz',ticks=ticks,z=zn.reshape(xx.shape),d=dn.reshape(xx.shape))
    def fn(v):return -scores(frames,'grid',v[0],v[1],var)[0][0]
    r=minimize(fn,[e[i],n[i]],method='L-BFGS-B',bounds=[(-extent,extent)]*2)
    if not r.success:print('fit warning',tag,r.message)
    dh=scores(frames,'grid',*r.x,var)[1][0]
    return dict(info,east=r.x[0],north=r.x[1],distance=np.linalg.norm(r.x),peak=-r.fun,depth=dh,
              devA=.5*min(r.fun,0.)**2-ss[0],devB=.5*min(r.fun,0.)**2-ss[1])
VARIANTS=dict(base={},raw={'mode':'raw'},quad={'mode':'quad'},cross={'mode':'cross'},sky={'mode':'sky'},
   pure={'pure':True},plane={'plane':True},bright={'dm':-.25},faint={'dm':.25},flat={'rate':'flat'},photon={'rate':'photon'},
   small={'radius':2.85},wide={'radius':5.},long={'span':.95},short={'span':.355},block={'block':45.},
   iid={'cov':'iid'},red={'cov':'red'},conservative={'cov':'conservative'},white={'cov':'white'},boxdur={'dur':TOT})
def run():
    rows=[];j=[]
    for tag,kw in VARIANTS.items():
        frames=[image(s,**kw)for s in SECS];assert all(frames)
        r=summary(frames,tag);rows.append(r)
        print(tag,'A B z',np.round([r[v] for v in ['zA','zB','score','east','north','A','B']],2),flush=True)
        for f in frames:j.append(dict(sec=f.sec,**summary([f],tag,quick=True)))
        if tag=='base':
            for f in frames:
                rows.append(summary([f],'single'+str(f.sec)))
                rows.append(summary([q for q in frames if q.sec!=f.sec],'drop'+str(f.sec)))
            for kind in ('tp','ffi'):
                rows.append(summary([q for q in frames if tapet(q.sec)==kind],kind))
            rows.append(summary(frames,'vary',True))
    a=pd.DataFrame(rows);a.to_csv(DIR/'image_summary.csv',index=False)
    pd.DataFrame(j).to_csv(DIR/'image_contributions.csv',index=False)
    print(a.head(14).round(2).to_string(index=False))
if __name__=='__main__':run()
