"""Saturation-aware check at the provisional 47.82 d clock.

Use complete column sums because charge spills along columns. Examine
aperture wings separately. Avoid evaluating a normal PRF at saturated cores.
Motion may still dominate apparent variability.
"""
from hd14412_extra import *
from multi_same import data
from scipy.optimize import minimize,minimize_scalar,least_squares
from scipy.linalg import cho_factor,cho_solve
from scipy.stats import chi2
from functools import lru_cache
from types import SimpleNamespace as NS
import focus_scene as ps
OUT=HOME/'pixels';OUT.mkdir(exist_ok=True)
@lru_cache(None)
def frame(s):
    h=body(0);a=data(T,s,'tp',False)
    if s in (97,105):
        d=ps.raw(T,s,'tp')
        a.ok=((d['QUALITY']&~32768)==0)&np.isfinite(a.t+a.sky)
        good=np.isfinite(a.pos).all(axis=1)&a.ok
        if sum(good)>12:
            for j in range(a.pos.shape[1]):a.pos[:,j]=np.interp(a.t,a.t[good],a.pos[good,j])
        else:a.pos=np.zeros((len(a.t),0))
    ok=a.ok&np.isfinite(a.pos).all(axis=1)
    bg=ok&(abs(delta(a.t,h.period,h.epoch))>.86*h.days)
    img=np.nanmedian(a.f[bg].astype(float),axis=0)
    bad=~np.isfinite(img)
    # Fit the reference star to unsaturated wings only. Median in the
    # target aperture is used for the normalization, not a core source fit.
    yy,xx=np.indices(a.shape);vals=img.copy();vals[img>33000]=np.nan
    r=ps.fitref(T,s,'tp',vals.reshape(a.shape));r.good=~bad;r.med=img.copy()
    r.f=np.nansum((img-r.background)[np.hypot(r.x,r.y)<5.])
    r.emp=(r.med-r.background)/r.f
    r.core=img>33000;r.X=xx.ravel();r.Y=yy.ravel()
    b=r.cat.iloc[1]
    r.near=r.T@np.array([b.x0-r.cat.x0.iat[0],b.y0-r.cat.y0.iat[0]])
    print(s,len(a.t),ok.sum(),r.core.sum(),round(r.f),r.shift.round(2),r.near.round(2))
    return a,r,ok
def get(s,c,how='motion',time_model='limb',maxcol=4.9):
    a,r,ok=frame(s);m=body(0);mid=m.epoch+c*m.period
    dt=a.t-mid
    good=ok&(abs(dt)<3*m.days);ix=np.flatnonzero(good)
    if len(ix)<11:return
    ix=min(np.split(ix,np.flatnonzero(np.diff(dt[ix])>max(.16,m.days*.95))+1),key=lambda i:min(abs(dt[i])))
    x=dt[ix];g=template(m,x,a.dt)
    if len(ix)<24 or np.sum(g)*a.dt<.21*m.days:return
    X=np.stack([np.ones_like(x),x],axis=1)
    if how=='quad':X=np.c_[X,x*x]
    if how!='plain':
        for row in a.pos[ix].T:
            if np.ptp(row)>1.e-8:X=np.c_[X,row-row.mean()]
    if how=='sky':X=np.c_[X,a.sky[ix]-a.sky[ix].mean()]
    X=np.c_[X,-g]
    H=np.linalg.pinv(X)
    mask=r.good&np.isfinite(a.f[ix]+a.e[ix]).all(axis=0)&(np.min(a.e[ix],axis=0)>0)
    mask&=(abs(r.x)<maxcol)&(abs(r.y)<7.3)
    F=a.f[ix][:,mask].astype(float);E=a.e[ix][:,mask].astype(float)
    W=H[-1]*1.e6/r.f
    v=W@F
    z=F-X@(H@F)
    wres=z*(W/np.sqrt(np.maximum(.1,1.-(H.T*X).sum(1))))[:,None]
    wi=(W**2)@(E**2)
    return NS(v=v,t=a.t[ix],r=r,mask=mask,wi=wi,noise=wres,s=s,c=c,X=X,I=ix,amp=g@W)
def native(z,mode='columns',cov='white',method='emp'):
    r=z.r;m=z.mask
    x=r.x[m];y=r.y[m];cols=r.X[m]
    if mode=='columns':D=np.eye(len(np.unique(cols)))[np.unique(cols,return_inverse=True)[1]]
    elif mode=='wing':
        keep=(~r.core[m])&(np.hypot(x,y)<4.95)
        D=np.eye(len(x))[:,keep]
    elif mode=='quiet':
        keep=~np.isin(cols,np.unique(r.X[r.core]))&(np.hypot(x,y)<4.95)
        D=np.eye(len(x))[:,keep]
    elif mode=='full':D=np.eye(len(x))
    f=z.v@D
    er=z.noise@D;white=D.T@(z.wi[:,None]*D)
    b=np.floor((z.t-z.t.min())*48).astype(int)
    hits=np.zeros((b.max()+1,D.shape[1]));np.add.at(hits,b,er)
    V=white if cov=='white'else .27*white+.37*er.T@er+.36*hits.T@hits
    Q=cho_solve(cho_factor(V),np.eye(len(V)))
    plane=D.T@np.stack([np.ones_like(x),x,y],axis=1)
    Q-=Q@plane@np.linalg.pinv(plane.T@Q@plane)@plane.T@Q
    def pupil(e,n):
        dx,dy=np.linalg.solve(r.T,[e,n])
        p=r.fn(x-dx,y-dy)
        if method=='emp':p+=(r.emp[m]-r.star[m])*np.exp(-.5*(dx*dx+dy*dy)/.6**2)
        return p@D
    return NS(f=f,c=z.c,pupil=pupil,Q=Q,Qf=Q@f,wres=er,r=r,hit=hits)
def evaluate(seq,neighbor=False,trial=(0.,0.)):
    us=[];vs=[];bs=[]
    for z in seq:
        g=z.pupil(*(z.r.near if neighbor else trial))
        us.append(g@z.Qf);vs.append(g@z.Q@g);bs.append(z.hit@(z.Q@g))
    H=sum(vs);amp=sum(us)/H
    return dict(depth=amp,se=H**-.5,red=np.linalg.norm(np.concatenate(bs))/H,ll=.5*H*max(0,amp)**2,z=amp*H**.5)
def run():
    out=[]
    for how in ['plain','motion','quad','sky']:
        obs=[get(s,c,how)for s,c in EX]
        for mode in ['columns','wing','quiet','full']:
            for cov in ['white','mix']:
                for cal in ['emp','lib']:
                    k=[native(z,mode,cov,cal)for z in obs if z is not None]
                    for cy,n in [('all',k),('train',[r for r in k if r.c not in [53,59]]),('test',[r for r in k if r.c in [53,59]])]+[(z.c,[z])for z in k]:
                        p=evaluate(n);q=evaluate(n,True)
                        out.append(dict(how=how,mode=mode,cov=cov,cal=cal,cy=cy,n=len(n),**p,comp=q['depth'],sc=q['se'],dl=p['ll']-q['ll']))
    d=pd.DataFrame(out);d.to_csv(OUT/'stats.csv',index=False)
    print(d[(d.cy=='train')&(d.cal=='emp')].drop(columns=['ll','sc']).round(2).to_string(index=False))
if __name__=='__main__':run()
