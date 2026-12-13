"""Independent extraction of the two bright stars through all nine events.

A joint PRF solves both fluxes per exposure. Two core apertures provide
PSF-insensitive controls. The large-aperture series measures dilution.
All use quality-zero TESS data. These are alternative reductions only.
"""
from tic425_phot import *
from scipy.special import logsumexp,softmax
from functools import lru_cache
AP=HOME/'aperture';AP.mkdir(exist_ok=True)
@lru_cache(24)
def weights(s,ctl):
    a,r,ok=frame(s,ctl)
    assert str(r.cat.ID.iloc[1])=='425561258' and str(r.cat.ID.iloc[0])==str(T)
    e=np.nanmedian(a.e[ok],axis=0)
    good=r.good&np.isfinite(e)&(e>0.)&np.isfinite(a.f[ok].sum(0))
    F=r.prf.T*r.cat.counts.to_numpy()
    P=np.column_stack([np.hypot(r.u-row.x,r.v-row.y)for row in r.cat.iloc[:2].itertuples()])
    good&=P.min(1)<5.
    cols={}
    for n in [2,4]:
        X=np.c_[F[:,:n],r.sky]
        sc=np.linalg.norm(X[good],axis=0)
        Q=np.linalg.pinv(X[good]/(sc[None,:]*e[good,None]))/e[good][None,:]/sc[:,None]
        for j in [0,1]:
            v=np.zeros_like(r.u);v[good]=Q[j]
            cols['psf'+str(n),j]=v
    for j in [0,1]:
        for name,rad in [('core',1.25),('outer',1.85),('wide',2.9)]:
            m=good&(P[:,j]<=rad)
            if name=='outer':m&=P[:,1-j]>2.85
            w=m.astype(float)
            w/=w@F[:,j]
            cols[name,j]=w
    out={}
    for (name,j),w in cols.items():
        okp=ok&np.isfinite(a.e[:,w!=0.]).all(1)
        val=np.nan_to_num(a.f.astype(float)-r.med[None,:])@w*1.e6
        err=np.sqrt(np.nan_to_num(a.e.astype(float)**2)@(w**2))*1.e6
        resp=w@F
        # Dilution and leakage into independent normalized core photometry.
        out[name,j]=SimpleNamespace(t=a.t,y=val,err=err,ok=okp,resp=resp,npix=(w!=0.).sum(),raw=a,r=r,w=w)
    return out
def make(s,cy,tc,ctl,rule,which,mode,k=0):
    d=weights(s,ctl)[rule,which]
    a=d.raw;m=body(k)
    mask=d.ok&(abs(a.t-tc)<3*m.days)&(d.err>0)
    ii=np.flatnonzero(mask)
    if len(ii)<9:return
    ii=min(np.split(ii,np.flatnonzero(np.diff(a.t[ii])>max(.16,.95*m.days))+1),key=lambda p:np.min(abs(a.t[p]-tc)))
    t=a.t[ii];x=t-tc
    y=d.y[ii].copy();err=d.err[ii]
    outside=abs(x)>.68*m.days
    g=template(m,x,a.dt)
    if len(ii)<11 or outside.sum()<7 or (g>.14).sum()<3:return
    X=basis(x,degree=2 if 'quad'in mode else 1)
    if 'plain'not in mode:X=np.column_stack([X,a.pos[ii]-np.mean(a.pos[ii],axis=0)])
    if 'sky'in mode:X=np.column_stack([X,a.sky[ii]-np.mean(a.sky[ii])])
    fixed=np.zeros_like(y)
    for l,p in enumerate(models()):
        if k==l:continue
        h=template(p,delta(t,p.period,p.epoch),a.dt)
        if (h>.02).sum()<1:continue
        if 'free'in mode:X=np.column_stack([X,h])
        else:fixed+=h*p.depth*d.resp[0]
    y+=fixed
    # Instrumental white floor and adjacent-pair check, excluding transits.
    use=outside[:-1]&outside[1:]&(np.diff(x)<1.6*a.dt)
    if use.sum()>8:
        scatter=mad(np.diff(y)[use])/np.sqrt(2.)
        err=err*max(.8,scatter/np.median(err))
    if np.linalg.matrix_rank(X)<X.shape[1]:return
    return SimpleNamespace(y=y,t=t,x=x,err=err,g=g,X=X,cy=cy,sec=s,dt=a.dt,which=which,leak=d.resp[1-which],
                            npix=d.npix,rule=rule,resp=d.resp,ctl=ctl,mode=mode,k=k)
def summary(ctl=True,known=False):
    groups={};visits=[]
    for s in [13]+SECS:
        for k,cy,tc in events(s):
            if k>0 and not known:continue
            m=body(k)
            for rule in ['psf4','psf2','core','outer','wide']:
                for mode in (['motion','motionsky','motionfree','plain','quadsky','quadskyfree'] if rule in ['psf4','core']and k==0 else ['motion']):
                    for j in [0,1]:
                        w=make(s,cy,tc,ctl,rule,j,mode,k)
                        if not w:continue
                        l=getcurve(w);a=joint([l],m.depth)
                        v=dict(ctl=ctl,k=k,s=s,cy=cy,mode=mode,star=j,rule=rule,leak=w.leak,npix=w.npix,dt=w.dt,npt=len(w.x))
                        visits.append(dict(**v,**a))
                        groups.setdefault((rule,j,mode,k),[]).append((w,l))
        print('sec',s,len(visits),flush=True)
    rows=[]
    for (rule,j,mode,k),group in groups.items():
        for key,fn in [('all',lambda w:True),('test',lambda w:w.sec==13),('train',lambda w:w.sec!=13),('distinct',lambda w:w.cy not in [-27,128] or k>0),('omit94',lambda w:w.sec!=94)]:
            us=[(w,l) for w,l in group if fn(w)]
            if not us:continue
            cases=[l for w,l in us]
            v=joint(cases,body(k).depth)
            meta=dict(ctl=ctl,kind=key,rule=rule,star=j,mode=mode,k=k,leak=np.median([w.leak for w,l in us]))
            rows.append(dict(**meta,**v))
    df=pd.DataFrame(rows)
    df.to_csv(AP/f'summary_{int(ctl)}.csv',index=False)
    pd.DataFrame(visits).to_csv(AP/f'events_{int(ctl)}.csv',index=False)
    print(df[(df.k==0)&(df.kind=='all')&(df['mode']=='motion')].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    summary(True,True);summary(False,False)
