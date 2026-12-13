"""Transit difference photometry and astrometric likelihoods.
Only aperture-independent fixed times and physical shapes from the TESS fit.
Pixel templates use the target's empirically calibrated frame and camera PRF.
"""
from multi_fit import *
from multi_ext_lock import check
import focus_scene as ps
from multi_controls import CONTROL
from scipy.optimize import minimize
from scipy.linalg import cho_factor,cho_solve
from scipy.ndimage import shift
from functools import lru_cache
import traceback
SP=U/'location';SP.mkdir(exist_ok=True)
def scores(t):
    return pd.read_csv(U/'fit_summary.csv').query('tic==@t and name=="main" and mult==1').iloc[0]
@lru_cache(None)
def cand(t):return SimpleNamespace(**scores(t).to_dict())
def templ(m,x,exp):
    g=-transit(x,m.period,m.k,m.b,m.days,m.u,m.v,exp=exp,n=7)/m.depth
    return np.where(abs(x)>.8*m.days,0.,g)
def drops(t,s,k):
    m=cand(t)
    v=lc(t,s)
    for i in cycles(v,m.period,m.epoch,m.days):
        tc=m.epoch+i*m.period
        yield tc,i
@lru_cache(30)
def data(t,s,k,control=False):
    if control:
        with np.load(CONTROL/f'{t}_{s}.npz')as f:a=dict(f)
    else:a=ps.raw(t,s,k)
    time=a['TIME'];exp=float(a['exp'])
    ok=(a['QUALITY']==0)if not control else np.ones(len(time),bool)
    ok&=np.isfinite(time)
    f=a['FLUX'].reshape(len(time),-1)
    e=a['FLUX_ERR'].reshape(len(time),-1)
    idx=np.arange(len(time))
    for name in ['POS_CORR1','POS_CORR2']:
        if name not in a:continue
        x=a[name].astype(float).ravel()
        good=np.isfinite(x)&ok
        if sum(good)>.6*sum(ok):a[name]=np.interp(idx,idx[good],x[good])
        else:a[name]=np.zeros(len(time))
    r=slice(None)
    if k=='tp':
        if control:sky=a['bkg']
        else:sky=np.nanmedian(a['FLUX_BKG'].reshape(len(time),-1),axis=1)
        pos=np.array([a['POS_CORR1'],a['POS_CORR2']]).T
    else:
        bY,bX=np.indices(a['FLUX'][0].shape)
        sky=np.nanmedian(f[:,np.hypot(bX-a['x'],bY-a['y']).ravel()>5.],axis=1)
        pos=np.zeros((len(time),0))
    ok&=np.isfinite(sky)
    return SimpleNamespace(t=time,dt=exp,ok=ok,f=f,e=e,k=k,sky=sky,pos=pos,shape=a['FLUX'][0].shape)
@lru_cache(40)
def ref(t,s,k):
    v=data(t,s,k)
    m=cand(t)
    good=v.ok&(abs(delta(v.t,m.period,m.epoch))>.86*m.days)&~block(t,v.t)
    img=np.nanmedian(v.f[good].astype(float),axis=0)
    a=ps.fitref(t,s,k,img.reshape(v.shape))
    assert a.f>0.
    a.empirical=(a.med-(a.model-a.star*a.f))/a.f
    return a
def gather(t,s,k,tc,m,mode='motion',control=False,span=None,mask=True,controlknown=False):
    a=data(t,s,k,control)
    x=a.t-tc
    d=m.days
    if span is None:span=min(.80,max(.39,d*2.75))
    ok=(abs(x)<span)&a.ok
    if mask:ok&=~block(t,a.t,1.65)
    if control or controlknown:
        q=cand(t)
        ok&=abs(delta(a.t,q.period,q.epoch))>.74*q.days
    if controlknown:
        for u in signals(t).itertuples():
            if u.pl_orbper!=m.period:ok&=~shape_k(a.t,u,.09,1.7)
    ids=np.flatnonzero(ok)
    if len(ids)<14:return
    ids=min(np.split(ids,np.flatnonzero(np.diff(a.t[ids])>max(.16,d*.95))+1),key=lambda v:min(abs(a.t[v]-tc)))
    x=x[ids]
    if sum(abs(x)<.5*d)<max(2.9,.21*d/a.dt) or sum(abs(x)>.66*d)<8:return
    g=templ(m,x,a.dt)
    X=basis(x,degree=2 if mode in ['quad','curve']else 1)
    if mode!='raw'and k=='tp':
        y=a.pos[ids];X=np.c_[X,y-y.mean(0)]
    if mode in ['sky','curve']:
        z=a.sky[ids];X=np.c_[X,z-z.mean()]
    X=np.c_[X,-g]
    if len(x)<X.shape[1]+9:return
    h=np.linalg.pinv(X,rcond=1.e-8)
    if np.linalg.norm(h[-1])>5.:return
    return SimpleNamespace(ids=ids,x=x,X=X,H=h,a=a,g=g,n=len(x),nin=sum(abs(x)<.5*d),left=sum(x<-.6*d),right=sum(x>.6*d))
def deltaimage(t,s,k,tc,m,mode='motion',control=False,radius=4.3,mask=True,controlknown=False):
    q=gather(t,s,k,tc,m,mode,control,mask=mask,controlknown=controlknown)
    if q is None:return
    a=q.a;r=ref(t,s,k)
    mask=(np.hypot(r.x,r.y)<radius)&r.good
    mask&=np.isfinite(a.f[q.ids]+a.e[q.ids]).all(0)&(np.nanmedian(a.e[q.ids],axis=0)>0.)
    if mask.sum()<12:return
    f=a.f[q.ids][:,mask].astype(float)
    e=a.e[q.ids][:,mask].astype(float)
    z=q.H@f
    res=f-q.X@z
    # Remove a freely varying photometric zero point from the spatial model.
    w=q.H[-1]*1e6/r.f
    loss=w@f
    wres=(w/np.sqrt(np.maximum(.12,1.-(q.X*q.H.T).sum(1))))[:,None]*res
    j=np.floor(q.x*1440/20.).astype(int)
    hit=np.zeros((j.max()-j.min()+1,mask.sum()))
    np.add.at(hit,j-j.min(),wres)
    W=np.diag(((e*w[:,None])**2).sum(0))
    C=wres.T@wres;L=hit.T@hit
    meta=dict(tic=t,s=s,k=k,tc=tc,n=q.n,nin=q.nin,left=q.left,right=q.right,maskn=mask.sum(),xmid=r.cat.x.iat[0],ymid=r.cat.y.iat[0],rate=r.f,mode=mode,control=control)
    return SimpleNamespace(t=t,s=s,k=k,tc=tc,r=r,C=C,W=W,L=L,f=loss,mask=mask,x=r.x[mask],y=r.y[mask],M=np.linalg.inv(r.T),
        emp=r.empirical[mask],lib=r.star[mask],meta=meta)
def prep(u,cov='mix',plane=True):
    if cov=='mix':k=.30*u.W+.40*u.C+.30*u.L
    elif cov=='white':k=u.W
    elif cov=='frame':k=.25*u.W+.75*u.C
    elif cov=='block':k=.28*u.W+.72*u.L
    elif cov=='diag':k=.2*u.W+.8*np.diag(np.diag(.5*u.L+.5*u.C))
    else:raise ValueError(cov)
    k+=np.eye(len(k))*np.median(np.diag(k))*1.e-7
    u.Q=cho_solve(cho_factor(k),np.eye(len(k)))
    B=np.c_[np.ones(len(k)),u.x,u.y]if plane else np.ones((len(k),1))
    u.Q-=u.Q@B@np.linalg.inv(B.T@u.Q@B)@B.T@u.Q
    u.Qf=u.Q@u.f
    return u
def at(u,e=0.,n=0.,cal='emp'):
    dx,dy=u.M@np.array([e,n])
    p=u.r.fn(u.x-dx,u.y-dy)
    if cal=='emp':
        # Tie the zero-offset template to the observed image, then translate
        # with the differential PRF only when near the target.
        p+=(u.emp-u.lib)*np.exp(-.5*(dx*dx+dy*dy)/.7**2)
    return p
def stat(frames,e=0.,n=0.,cal='emp',data=None,diff=False):
    us=[];vs=[]
    for i,u in enumerate(frames):
        E,N=(e[i],n[i])if diff else (e,n)
        z=at(u,E,N,cal)
        us.append(z@u.Qf if data is None else z@u.Q@data[i])
        vs.append(z@u.Q@z)
    K=np.sum(us);H=np.sum(vs)
    if H<=1.e-20:return dict(dep=np.nan,err=np.inf,z=0.,ll=0.)
    return dict(dep=K/H,err=H**-.5,z=K/np.sqrt(H),ll=.5*max(0.,K)**2/H)
def fitpos(frames,cal='emp',data=None):
    def target(p):
        return -stat(frames,*p,cal=cal,data=data)['ll']
    r=minimize(target,[0.,0.],method='L-BFGS-B',bounds=[(-35,35)]*2,options={'ftol':1.e-11,'eps':1.e-4})
    c=r.x
    a=stat(frames,cal=cal,data=data)
    b=stat(frames,*c,cal=cal,data=data)
    if not np.isfinite(r.fun):raise ValueError
    E,N=np.eye(2)*.12
    v=target(c)
    h=np.array([[target(c+x+y)-target(c-x+y)-target(c+x-y)+target(c-x-y)for y in [E,N]]for x in [E,N]])/(4*.12**2)
    z=np.linalg.pinv(h)
    return dict(east=c[0],north=c[1],sep=np.hypot(*c),gain=b['ll']-a['ll'],se=np.sqrt(abs(z[0,0])),sn=np.sqrt(abs(z[1,1])),en=z[0,1],
            peak_dep=b['dep'],peak_z=b['z'],**a)
def subset(t,mode='motion',ctl=False,ffi=True):
    m=cand(t)
    frames=[]
    for s in sorted(star(t).secs+(star(t).full if ffi and not ctl else [])):
        k='tp' if s in star(t).secs else 'ffi'
        if not ps.sub(t,s,k).exists():continue
        for tc,i in drops(t,s,k):
            v=deltaimage(t,s,k,tc,m,mode,ctl)
            if v is None:continue
            v.meta['cycle']=i
            frames.append(prep(v))
    return frames
def cat_offsets(f,row):
    off=[]
    for u in f:
        a=ps.coords(u.t,u.s,u.k)
        if 'id'in row and str(row['id']) in a.id.values:
            b=a.loc[a.id==str(row['id'])].iloc[0]
            off.append(u.r.T@np.array([b.x0-a.x0.iat[0],b.y0-a.y0.iat[0]]))
        else:off.append(np.array([row['east'],row['north']]))
    return np.array(off).T
def catalogs(t):
    a=ps.catalog(t).copy()
    a=a[(a.r<95.)&(a.mag<a.mag.iat[0]+9.8)]
    g=[dict(id=v.id,ID=str(v.ID),mag=v.mag,r=v.r)for v in a.itertuples()]
    if t==B:
        # TIC entry and the much fainter Gaia DR4 source at similar coordinates.
        p=ps.gettic(t);x=p[p.ID.astype(str)=='10001075348'].iloc[0]
        b=a.iloc[0]
        e=(float(x.ra)-b.ra)*3600.*np.cos(np.deg2rad(b.dec))
        n=(float(x.dec)-b.dec)*3600.
        g.append(dict(id='TIC-10001075348',ID='10001075348',mag=x.Tmag,r=np.hypot(e,n),east=e,north=n))
    return g
def analyze(t):
    rows=[];details=[];sources=[]
    for mode in ['motion','sky','raw','curve','quad']:
        fr=subset(t,mode)
        for u in fr:
            details.append(dict(**u.meta,**stat([u])))
        print('events',t,mode,[(a.s,a.meta['cycle'],round(stat([a])['z'],2))for a in fr],flush=True)
        for cov in (['mix','frame','white','diag','block']if mode=='motion'else['mix']):
            for plane in ([True,False]if cov=='mix'and mode=='motion'else[True]):
                for u in fr:prep(u,cov,plane)
                sets={'all':fr}
                if mode=='motion' and cov=='mix' and plane:
                    sets.update({f'drop{v.meta["cycle"]}':[u for u in fr if u is not v] for v in fr})
                    if t==A:sets['spoc']=[u for u in fr if u.k=='tp']
                    if t==J:sets['pair']=[u for u in fr if u.meta['cycle']in (28,42)]
                for sel,f in sets.items():
                    for cal in ['emp','lib']:
                        loc=fitpos(f,cal)
                        test=dict(tic=t,mode=mode,cov=cov,plane=plane,subset=sel,cal=cal,nframe=len(f))
                        rows.append(dict(**test,**loc))
                        if sel!='all'or cov!='mix'or not plane:continue
                        for row in catalogs(t):
                            e,n=cat_offsets(f,row)
                            v=stat(f,e,n,cal,diff=True)
                            sources.append(dict(**test,**row,e_med=np.median(e),n_med=np.median(n),**v,loss=loc['ll']-v['ll']))
    for k,a in [('events',details),('modes',rows),('sources',sources)]:pd.DataFrame(a).to_csv(SP/f'{t}_{k}.csv',index=False)
    z=pd.DataFrame(rows)
    print(z[(z['subset']=='all')&(z['cov']=='mix')&z.plane][['tic','mode','cal','east','north','se','sn','gain','dep','err']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    for t in map(int,sys.argv[1:]):
        try:analyze(t)
        except Exception:traceback.print_exc()
