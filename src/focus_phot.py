"""Calibrated pixel reductions at fixed, independently defined clocks.

Extract four deliberately different linear aperture sums at each visit.
Compute local correlated noise diagnostics. Reject no window because a
measurement looked inconsistent. The alternative reductions of each visit
share photons. No combining them as if independent.
"""
from multi_flag import *
from scipy.linalg import qr
from scipy.special import logsumexp
from scipy.stats import norm
def requests_for(t):
    if t in NEW:
        h=define(t)
        d=pd.read_csv('results/short_check/C.csv').query('typ=="pdc" and tic==@t').iloc[0]
        for _,s,k,mid in jobs(t):
            for b in mid:yield t,s,k,b,h.d,d.raw_dep,'primary',round((b-h.e)/h.p)
    elif t==C:
        p=24.60487151041333;e=1604.100789226553
        for n,s in [(0,11),(30,38),(101,100),(60,65),(102,101),(103,102)]:
            yield t,s,('tp'if s in [11,38,100]else'ffi'),e+n*p,0.07665069,25984.,'primary',n
    elif t==L:
        for label,e,p,d,dep,ns in [
             ('long',1421.4228472111836,37.81774435240976,.039455132345,6590.36,[(4,0),(108,76),(109,77)]),
             ('short',1421.42169497775,12.7740040083015,.054941952724,4000.,[(4,0),(4,1),(31,57),(31,58),(108,225),(108,226),(109,227),(109,228)])]:
            for s,n in ns:
                for k in (['tp']if s in [4,31]else ['tp','ffi']):
                    yield t,s,k,e+n*p,d,dep,label,n
def robust_curve(A,x):
    # Residualize new predictors against the fixed trend, skipping collinear ones.
    if x is None:return A
    for c in np.atleast_2d(x):
        b=np.asarray(c,dtype='f8')
        if not np.isfinite(b).all():continue
        z=b-A@np.linalg.lstsq(A,b,rcond=None)[0]
        sig=np.sqrt(np.mean(z**2))
        if sig>max(1.e-10,1.e-8*np.std(b)):A=np.c_[A,z/sig]
    return A
def make_scene(t,s,k,tc,d,allowflag=True,span=.6):
    a=raw(t,s,k)
    q=a['QUALITY']
    x=a['TIME']-tc
    full=(abs(x)<span)&np.isfinite(a['TIME'])
    if allowflag:full&=((q&~(128|4096|32768|2048|16384))==0)
    else:full&=(q==0)
    f0=a['FLUX'][:,int(round(float(a['y']))),int(round(float(a['x'])))]
    full&=np.isfinite(f0)
    if sum(full)<40 or sum(full&(abs(x)<.5*d))<min(5,.45*d/float(a['exp'])):return
    # Alternate sampling of the same exposures. Use TESSCut time stamps directly,
    # as their sub-cadence timing uncertainty is negligible at this resolution.
    x=x[full];q=q[full]
    exp=float(a['exp'])
    off=abs(x)>.78*d
    if off.sum()<20:return
    img=a['FLUX'][full].astype(float)
    err=a['FLUX_ERR'][full].astype(float)
    if not (np.nanmedian(err)>0.):return
    ref=np.nanmedian(img[off],axis=0)
    model=fitref(t,s,k,ref)
    n=len(x)
    f=img.reshape(n,-1);e=err.reshape(n,-1)
    sky=np.nanmedian(f[:,np.hypot(model.x,model.y)>4.45],axis=1)
    pos=[]
    if k=='tp':
        for key in ['POS_CORR1','POS_CORR2']:
            b=a[key][full].astype(float)
            r=np.isfinite(b)
            if r.sum()>.7*len(r):pos.append(np.interp(x,x[r],b[r]))
        b=a['FLUX_BKG'][full].astype(float)
        sky=np.nanmedian(b.reshape(n,-1),axis=1)
    contributors=np.isfinite(f+e).all(0)&(np.nanmedian(e,axis=0)>0.)
    if contributors.sum()<12:return
    rate=model.f if t!=C else model.cat.rate.iat[0]
    if rate<=0:return
    g=template(x,d,exp)
    return SimpleNamespace(t=t,s=s,k=k,tc=tc,d=d,x=x,q=q,off=off,exp=exp,g=g,f=f,e=e,sky=sky,model=model,
                  pos=pos,pixels=contributors,ap=(a['mask'].ravel()&2)>0,rate=rate)
def weight(a,ap):
    m=a.model;r=np.hypot(m.x,m.y);good=a.pixels
    p=m.star
    scale=np.nanmedian(a.e[a.off],axis=0)
    if ap in ['optimal','prf','motion']:
        v=good&(r<4.8)
        w=np.where(v,1./scale**2,0.)
        X=m.sky.copy()
        if ap=='motion':
            dx=m.x;dy=m.y
            grad=np.stack([(m.fn(dx+.005,dy)-m.fn(dx-.005,dy))*100.,(m.fn(dx,dy+.005)-m.fn(dx,dy-.005))*100.],axis=1)
            X=np.c_[X,grad]
        if ap=='optimal':
            # Effective profile from the center, wings kept from the PRF.
            core=(m.med-m.background-np.sum(m.prf[1:]*m.cat.counts.to_numpy()[1:,None],axis=0))/a.rate
            p=np.where(r<=2.0,np.maximum(0.,core),p)if a.t!=C else p
            p=p/p.sum()
        z=p-X@np.linalg.lstsq(X*w[:,None]**.5,p*w**.5,rcond=1.e-8)[0]
        u=z*w
    elif ap=='spoc':
        if a.k!='tp':return
        u=np.array(good&a.ap,dtype=float)
    else:
        rad=float(ap.replace('rad',''))/10.
        c=good&(r<rad)
        sk=good&(r>=3.8)&(r<=6.)
        if sk.sum()<4:return
        # Make the aperture exactly insensitive to constant and first-order sky.
        u=c.astype(float)
        X=m.sky
        u[sk]=-np.linalg.pinv(X[sk].T,rcond=1.e-7)@np.sum(X[c],axis=0)
    resp=u@p
    if not np.isfinite(resp)or resp<=0:return
    return u/resp/a.rate
def series(a,ap):
    u=weight(a,ap)
    if u is None:return
    y=np.nan_to_num(a.f)@u*1.e6
    err=np.sqrt(np.nan_to_num(a.e*a.e)@(u*u))*1.e6
    y-=np.median(y[a.off])
    x=a.x
    diff=a.off[:-1]&a.off[1:]&(np.diff(x)<1.5*a.exp)
    if diff.sum()<8:return
    amp=robust(np.diff(y)[diff])/np.sqrt(2.)
    err*=max(.85,amp/np.median(err))
    return y,err
def fitflux(a,y,err,base,depth):
    b=basis(a.x,2 if 'quad'in base else 1)
    if 'pos'in base:b=robust_curve(b,a.pos if len(a.pos) else None)
    if 'sky'in base:b=robust_curve(b,a.sky)
    z,v=fixed(a.x,y,b,err,a.g,red='broad'if a.t in (L,C)else'reference',ref=depth,out=True)
    z['scatter']=robust(v[a.off]);z['stderr']=np.median(err)
    return z,v
def extract(row,allowflag=True,write=False,span=None,details=False):
    t,s,k,m,d,depth,label,n=row
    if span is None:span=max(d*3.,.5)
    a=make_scene(t,s,k,m,d,allowflag=allowflag,span=span)
    if a is None:return []
    head=dict(tic=t,s=s,k=k,tc=m,d=d,dep=depth,label=label,n=n,flagged=allowflag,span=span,
        n_in=sum((abs(a.x)<.5*d)),n_good=sum((abs(a.x)<.5*d)&(a.q==0)),left=sum(a.x<-.75*d),right=sum(a.x>.75*d),
        dx=a.model.shift[0],dy=a.model.shift[1],rate=a.rate)
    rows=[]
    if write:frame=pd.DataFrame(dict(t=a.x+m,x=a.x,g=a.g,quality=a.q,sky=a.sky))
    for ap in ['optimal','prf','rad17','rad25','motion','spoc']:
        series1=series(a,ap)
        if series1 is None:continue
        y,err=series1
        if write:frame[ap]=y;frame[ap+'_err']=err
        for b in (['line','quad','pos_sky','quad_pos_sky'] if details else ['line','quad_pos_sky']):
            res,z=fitflux(a,y,err,b,depth)
            rows.append(dict(**head,ap=ap,base=b,**res))
            if write and b=='quad_pos_sky':frame[ap+'_res']=z
    if write:
        if a.pos:frame['dx'],frame['dy']=a.pos[0],a.pos[-1]
        frame.to_csv(OUT/f'meas_{t}_{s}_{k}_{label}_{n}.csv',index=False)
    return rows
def run(t,flag=True,write=True):
    q=[]
    for row in requests_for(t):
        try:q.extend(extract(row,allowflag=flag,write=write,details=t in (L,C)))
        except Exception:
            traceback.print_exc(limit=3)
            print('failed',row)
    df=pd.DataFrame(q)
    if df.empty:print(t,'no usable');return
    df.to_csv(OUT/f'flux_{t}_{int(flag)}.csv',index=False)
    z=df.query('ap=="optimal" and base=="quad_pos_sky"')
    if t in (L,C):print(z[['s','k','label','n','dep','n_in','n_good','rate','depth','lo','hi','delta']].round(1).to_string(index=False))
    print(t,'observed',len(z),'LL',z.groupby(['k','label']).delta.sum().round(2).to_dict(),flush=True)
if __name__=='__main__':
    for t in map(int,sys.argv[1:]):run(t)

