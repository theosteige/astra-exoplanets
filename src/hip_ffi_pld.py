"""Study attitudinal errors in 200 s TESS images by out-of-transit calibration.
Train regression on time differences at other epochs. A common multiplicative
signal cancels from the normalized image regardless of its shape. Contaminants
and background may weaken this cancellation. See the injection tests.
"""
from hip_ffi_phot import *
from scipy.linalg import solve
from scipy.special import logsumexp
from scipy.ndimage import uniform_filter1d
from functools import lru_cache
from math import sqrt
def mask_training(t):
    keep=np.ones(len(t),bool)
    for label,(p,e,k,b,h) in BODIES.items():
        keep&=abs(phase(t,p,e))>max(.27 if label=='outer' else .08,h/24.)
    return keep
def sky_model(im,rad,train):
    # sky alternatives use a robust reference removed separately at each pixel
    y,x=np.indices(rad.shape)
    med=np.median(im[:,rad>4.],1)
    u=im-med[:,None,None]
    avg=np.nanmedian(u[train],0)
    r=u-avg
    good=(rad>3.8)&(avg<max(20.,np.nanmax(avg)*.005))&(avg>-100)
    phi=np.stack([np.ones(rad.shape),x-6,y-6],2)/np.array([1.,6.,6.])
    v=phi[good];j=r[:,good]
    d=j@np.linalg.pinv(v).T
    plane=d@phi.reshape(-1,3).T
    median=np.median(j,1)
    return u,r,avg,med,plane.reshape(r.shape),median,d
def predictors(val,avg,rad):
    y,x=np.indices(rad.shape)
    near=rad<2.65
    ref=val[:,near].sum(1)
    a=val[:,near]/ref[:,None]
    cx,cy=a@x[near],a@y[near]
    xx,xy,yy=a@(x[near]**2)-cx*cx,a@(x[near]*y[near])-cx*cy,a@(y[near]**2)-cy*cy
    xx0,xy0,yy0=xx-np.median(xx),xy-np.median(xy),yy-np.median(yy)
    dx,dy=cx-np.median(cx),cy-np.median(cy)
    aux=np.column_stack((dx,dy,xx0,xy0,yy0))
    mot=np.c_[aux,dx*dy,dx*dx,dy*dy]
    return a,aux,mot
def lagged(t,training,width):
    # First differences normally remove long-term variability without fitting
    # the transit phase. A fixed detector lag is used within observing blocks.
    base=np.nanmedian(np.diff(t))
    steps=[width] if isinstance(width,int) else list(width)
    j=[];k=[]
    ix=np.arange(len(t))
    for n in steps:
        mask=training[n:]&training[:-n]&(t[n:]-t[:-n]<base*1.5*n)
        j.append(ix[n:][mask]);k.append(ix[:-n][mask])
    return np.concatenate(j),np.concatenate(k)
def regression(t,features,f,keep,lag=(1,5,20),ridge=1.,trim=True):
    # Robust first-order pixel level or centroid regression. Lock each
    # coefficient to the region outside transits.
    logf=np.log(np.maximum(f,.01*np.nanmedian(f[keep])))
    train=keep&np.isfinite(features).all(1)&np.isfinite(logf)
    j,k=lagged(t,train,lag)
    D=features[j]-features[k];y=logf[j]-logf[k]
    A=features-np.median(features[train],0)
    sd=np.quantile(abs(D),.50,axis=0)*1.4826
    include=sd>1e-12
    D=D[:,include]/sd[include];A=A[:,include]/sd[include]
    w=np.ones(len(y))
    for j in range(4 if trim else 1):
        wt=D.T*w
        b=solve(wt@D+np.eye(D.shape[1])*len(y)*ridge,wt@y,assume_a='pos')
        err=y-D@b
        w=np.minimum(1.,4.5*robust(err)/(abs(err)+1.e-16))
    pred=A@b
    return f*np.exp(-np.clip(pred,-.08,.08)),pred
def frame_data(sec):
    t,ff,err,exp,rad,idx,q=inputs(sec)
    train=mask_training(t)
    sky,r,avg,med,plane,common,d=sky_model(ff,rad,train)
    return dict(sec=sec,t=t,exp=exp,rad=rad,idx=idx,q=q,train=train,sky=sky,r=r,avg=avg,med=med,plane=plane,common=common,d=d)
def analyze(a,method='plane',mag=None,full=False,ratios=None):
    sec,t,exp,rad,idx,q,train,sky,r,avg,med,plane,common,d=[a[k]for k in ('sec','t','exp','rad','idx','q','train','sky','r','avg','med','plane','common','d')]
    if method=='simple':f=sky.copy()
    elif method=='plane':f=sky-plane
    elif method=='ring':f=sky-common[:,None,None]
    else:raise ValueError(method)
    img=f[:,rad<=2.].sum(1)
    qmask=(img>np.median(img)*.85)&(img<np.median(img)*1.15)
    train=train&qmask
    if ratios is not None:train&=ratios
    if mag is not None:
        # Stationary field sky stays in the measurements, only scale the
        # approximate local stellar image. Negative mag brightens the star.
        fac=np.clip(avg-2.,0,None)
        fac[rad>3.8]=0.
        f=f-fac*mag[:,None,None]*1.e-6
    a,aux,motion=predictors(f,avg,rad)
    out=dict(t=t,sec=sec,exp=exp,frame=idx,q=q,sky=med,common=common,planeX=d[:,1],planeY=d[:,2],
             good=qmask,train=train,dx=aux[:,0],dy=aux[:,1],xx=aux[:,2],xy=aux[:,3],yy=aux[:,4])
    out['jitter']=np.hypot(out['dx'],out['dy'])
    out['width']=out['xx']+out['yy']
    out['motion_distance']=np.sqrt(np.sum(((aux-np.median(aux[train],0))/(1.4826*np.median(np.abs(aux[train]-np.median(aux[train],0)),0)))**2,1))
    for i in [1.5,2.,2.5,3.,4.] if full else [2.5]:
        y=f[:,rad<=i].sum(1);tag=str(i).replace('.','')
        out['raw'+tag]=y
        for name,features,ridge,lag in [('pld',a,1.,(1,5,20)),('mom',motion,.10,(1,5,20))]:
            c,v=regression(t,features,y,train,lag=lag,ridge=ridge)
            out[name+tag]=c
            if i==2.5:out['effect_'+name]=1e6*v
        if full and i==2.5:
            for name,features,ridge,lag in [('pldw',a,10.,(1,5,20)),('pldl',a,.1,(1,5,20)),('pld0',a,.005,(1,5,20)),('short',a,1.,1),('long',a,1.,35),('all',a,1.,(2,12,60,240))]:
                c,v=regression(t,features,y,train,lag=lag,ridge=ridge)
                out[name+tag]=c
    return pd.DataFrame(out)
def variants(sec):
    a=frame_data(sec)
    rows=[]
    for name in ['plane','simple','ring']:
        d=analyze(a,name,full=True)
        d.to_parquet(D/f'ffi_{sec}_{name}.parquet',index=False)
        for key in d.columns:
            if not key[-1].isdigit():continue
            for span,deg in [(.60,1),(.60,2),(.9,1),(.9,2)]if name=='plane' else [(.6,1)]:
                val=measure(d[d.good],sec,key,span=span,degree=deg)
                if val is None:continue
                row,curves=val
                row.update(background=name)
                noise=curves.flat+curves.depth
                row.update(maxres=np.max(np.abs(noise)),stdev=np.std(noise))
                rows.append(row)
                if span==.60 and deg==1 and name=='plane' and key in ['raw25','pld25','mom25']:
                    curves.to_csv(D/f's{sec}_{key}.csv',index=False)
    z=pd.DataFrame(rows)
    z.to_csv(D/f'variants_{sec}.csv',index=False)
    v=z[(z.deg==1)&(z.span==.6)&(z.background=='plane')&z.key.isin(['raw20','raw25','pld25','mom25','pldw25','pldl25','pld0'+'25','pld30','pld40'])]
    print(v[['sec','key','white','red_rms','depth','lo','hi','delta','maxres']].round(1).to_string(index=False),flush=True)
def injection(sec):
    # Zero-leakage calibration at the candidate event: injections retained in
    # the entire reduction and compared against the original on identical frames.
    a=frame_data(sec)
    t=a['t'];h=shape(t,'outer',exp=a['exp'])
    rows=[]
    for name in ['plane','simple']:
        base=analyze(a,name,full=True)
        for dep in [-811.,811.,1600.]:
            d=analyze(a,name,mag=dep*h,full=True)
            for key in d:
                if not key[-1].isdigit():continue
                r=1.-d[key]/base[key]
                keep=(h>.02)&base.good
                m=r[keep].to_numpy()*1.e6/dep
                scale=(h[keep]@m)/(h[keep]@h[keep])
                rows.append(dict(sec=sec,background=name,key=key,depth=dep,scale=scale,max=np.max(np.abs(m-h[keep]))))
    z=pd.DataFrame(rows)
    z.to_csv(D/f'injection_{sec}.csv',index=False)
    print('response',sec,z.groupby('key').scale.median()[['raw25','pld25','mom25']].round(5).to_dict())
if __name__=='__main__':
    for s in [int(i)for i in sys.argv if i.isdecimal()]:
        if 'variants'in sys.argv:variants(s)
        if 'inject'in sys.argv:injection(s)
