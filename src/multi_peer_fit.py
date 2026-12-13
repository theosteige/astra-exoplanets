"""Contrast simultaneous stars and fit nuisance motion using only other stars.
Out-of-transit images calibrate the response to measured pointing. Also
fit without extrapolation, reporting the effects of fitting nuisance terms.
"""
from multi_peers import *
from scipy.linalg import lstsq
from scipy.optimize import minimize
def pc(a,n=4):
    z=a.copy()
    z-=np.nanmedian(z,axis=0)
    scale=1.4826*np.nanmedian(np.abs(np.diff(z,axis=0)),axis=0)
    z/=np.maximum(scale,1.e-7)
    z=np.clip(np.nan_to_num(z),-24.,24.)
    p=np.linalg.svd(z,full_matrices=False)[0][:,:n]
    return p
def dirs(a,q):
    x=a[1:,5:7,:].transpose(2,0,1).astype(float)
    m=a[1:,3:5,:].transpose(2,0,1).astype(float)
    m-=np.nanmedian(m,axis=0)
    d=q[['dx','dy']].to_numpy()
    good=(np.isfinite(x).all(2).mean(0)>.97)
    b=np.c_[np.ones(len(d)),d,d**2,d[:,0]*d[:,1]]
    if sum(good)<8:good=np.ones_like(good)
    xx=x[:,good];xx=np.where(np.isfinite(xx),xx,np.nanmedian(xx,axis=1)[:,None,:])
    pos=np.einsum('j,ijk->ik',np.linalg.pinv(b[good])[0],xx)
    used={'plain':None,'own':a[0,5:7,:].T.astype(float),'peerPos':pos,'medianPos':np.nanmedian(x,axis=1),
        'peerMom':np.nanmedian(m,axis=1),'mom3':pc(m.reshape(len(m),-1),3),'mom6':pc(m.reshape(len(m),-1),6)}
    p=a[1:,1,:].T.astype(float)
    used['mom+flux']=np.c_[used['mom3'],pc(p,3)]
    return used
def basic(t,s,tc,m,other_bodies=None):
    file=C/f'{t}_{s}.npz'
    if not file.exists():return
    with np.load(file)as h:time=h['time'];z=h['data'].astype(float)
    q=pd.read_csv(file.with_suffix('.csv'))
    raw=data(t,s,'tp',True)
    idx=np.searchsorted(raw.t,time-.0002).clip(0,len(raw.t)-1)
    cd=np.diff(raw.t,prepend=raw.t[0])
    win=abs(time-tc)<min(1.10,max(.37,3.*m.days))
    win&=abs(time-raw.t[idx])<.0002
    win&=raw.ok[idx]&np.isfinite(z[0,1])&np.isfinite(z[0,5:]).all(0)
    win&=np.isfinite(z[1:,1,:]).mean(0)>.60
    win&=np.isfinite(z[1:,5,:]).mean(0)>.60
    ii=np.flatnonzero(win)
    if len(ii)<15:return
    tt=time[ii]-tc
    ii=min(np.split(ii,np.flatnonzero(np.diff(tt)>max(.16,m.days*.95))+1),key=lambda k:np.min(abs(time[k]-tc)))
    sub=idx[ii];x=time[ii]-tc
    if len(ii)<18 or sum(abs(x)<.5*m.days)<4 or sum(abs(x)>.73*m.days)<9:return
    a=z[:,:,ii]
    g=template(m,x,raw.dt)
    X=basis(x,degree=1)
    cells={}
    for k in (others_k(t)+[cand(t)] if other_bodies is None else other_bodies):
        sh=delta(time[ii],k.period,k.epoch)
        if abs(delta(tc,k.period,k.epoch))<.3*k.days:continue
        h=template(k,sh,raw.dt)
        if sum(h>.02)>=2:cells[k.epoch]=h
    if len(cells):X=np.c_[X,np.stack(list(cells.values())).T]
    if np.linalg.norm(g)<.4:return
    return SimpleNamespace(t=t,s=s,tc=tc,m=m,z=a,time=time[ii],x=x,q=q,X=X,g=g,raw=raw,sub=sub,dt=raw.dt,dirs=dirs(a,q))
def field_stats(v,mode='plain'):
    x=v.x;g=v.g;X=v.X
    peer=v.dirs[mode]
    if peer is not None:X=np.c_[X,peer-np.mean(peer,axis=0)]
    z=v.z;rows=[]
    for typ in (0,1):
        for i,a in enumerate(z[:,typ]):
            good=np.isfinite(a)
            if good.sum()<.76*len(x)or sum(g[good]>.20)<3:continue
            X0=np.c_[X,-g][good]
            if np.linalg.matrix_rank(X0)<X0.shape[1]:continue
            f=a[good]
            y=(f/np.median(f)-1.)*1.e6
            if not i:
                y/=lc(v.t,v.s).fac if typ==1 else 1.
            H=np.linalg.pinv(X0)
            d=H[-1]
            r=y-X0@(H@y)
            bins=np.floor(x[good]*36).astype(int)
            x0=np.bincount(bins-bins.min(),weights=d*r)
            se=max(np.linalg.norm(x0),np.linalg.norm(d)*np.std(r))
            dep=d@y
            rows.append(dict(tic=v.t,s=v.s,tc=v.tc,how=mode,typ=typ,i=i,id=int(v.t if i==0 else v.q.tic.iat[i-1]),
                  depth=dep,rms=np.std(r),err=se,z=dep/se,n=len(f)))
    return rows
def pixel_test(v):
    r=ref(v.t,v.s,'tp')
    a=v.raw
    f=a.f[v.sub];e=a.e[v.sub]
    mask=(np.hypot(r.x,r.y)<4.3)&r.good&np.isfinite(f+e).all(0)&(np.nanmedian(e,axis=0)>0)
    F=f[:,mask].astype(float)
    F-=np.median(F,axis=0);F*=1.e6/r.f
    err=e[:,mask].astype(float)*1e6/r.f
    n=len(F);x=v.x;g=v.g
    out=[]
    for name,pcdir in v.dirs.items():
        X=v.X.copy()
        if pcdir is not None:
            if not np.isfinite(pcdir).all():continue
            X=np.c_[X,pcdir-pcdir.mean(0)]
        for policy in (['full']if name=='plain'else ['full','off']):
            Z=np.c_[X,-g];H=np.linalg.pinv(Z,rcond=1e-8)
            d=H[-1]
            if policy=='off':
                ok=abs(x)>.71*v.m.days
                if sum(ok)<X.shape[1]+8:continue
                active=np.any(abs(X[ok])>1.e-9,axis=0)
                if not np.all(active):continue
                f0=np.linalg.pinv(X[ok],rcond=1.e-8)
                d=-g/(g@g);d[ok]-=d@X@f0
            loss=d@F
            res=F-Z@(H@F)
            wres=res*(d/np.sqrt(np.maximum(.10,1.-(Z*H.T).sum(1))))[:,None]
            j=np.floor(x*1440/20).astype(int)
            hit=np.zeros((j.max()-j.min()+1,mask.sum()))
            np.add.at(hit,j-j.min(),wres)
            W=np.diag(((err*d[:,None])**2).sum(0))
            u=SimpleNamespace(t=v.t,s=v.s,k='tp',r=r,C=wres.T@wres,W=W,L=hit.T@hit,f=loss,mask=mask,x=r.x[mask],y=r.y[mask],
                  M=np.linalg.inv(r.T),emp=r.empirical[mask],lib=r.star[mask])
            prep(u)
            fit=fitpos([u])
            dv=stat([u],-2.5946705,15.063823)
            h=v.dirs['peerPos']
            event=d@(h-np.nanmedian(h,axis=0))
            aown=v.dirs['own']
            pos=d@(aown-np.nanmedian(aown,axis=0))
            out.append(dict(tic=v.t,s=v.s,tc=v.tc,method=name,policy=policy,n=n,left=sum(x<-.58*v.m.days),right=sum(x>.58*v.m.days),
                n_in=sum(g>.20),**fit,dl_dv=fit['ll']-dv['ll'],peer_x=event[0],peer_y=event[1],own_x=pos[0],own_y=pos[1],weight=np.linalg.norm(d)))
    return out
def visit(t,s):
    m=cand(t)
    allx=[];allp=[]
    for tc in dates(t,s):
        x=basic(t,s,tc,m)
        if x is None:continue
        for mth in ['plain','peerPos','mom3','mom+flux']:
            allx.extend(field_stats(x,mth))
        allp.extend(pixel_test(x))
    return allx,allp
def summarize(D):
    rows=[]
    for (t,s,tc,how,typ),a in D.groupby(['tic','s','tc','how','typ']):
        test=a[a.i==0]
        if not len(test):continue
        r=test.iloc[0]
        v=a[a.i!=0]
        b=v[v.z.abs()<9]
        if len(b)<5:continue
        dep=b.depth.median();z=b.z.median()
        rows.append(dict(tic=t,s=s,tc=tc,how=how,typ=typ,others=len(v),depth=r.depth,se=r.err,z=r.z,
                 median=dep,median_z=z,scale=robust(b.z),ngt=sum(v.z>=r.z),n3=sum(v.z>3.),nminus3=sum(v.z< -3.),
                 scatter=robust(b.depth),trim_err=np.std(b.depth)/np.sqrt(len(b))))
    return pd.DataFrame(rows)
def run():
    allx=[];allp=[]
    for t in (A,J,B):
        for s in star(t).secs:
            if not (C/f'{t}_{s}.npz').exists():continue
            try:
                x,p=visit(t,s)
                allx.extend(x);allp.extend(p)
                print(t,s,len(x),len(p),flush=True)
            except Exception as e:traceback.print_exc(limit=4)
    x=pd.DataFrame(allx);p=pd.DataFrame(allp)
    x.to_csv(P/'controls.csv',index=False)
    p.to_csv(P/'positions.csv',index=False)
    summarize(x).to_csv(P/'apertures.csv',index=False)
    print(p[(p.s==90)][['method','policy','n','east','north','dep','err','gain','dl_dv','peer_x','peer_y']].round(5).to_string(index=False))
if __name__=='__main__':run()

