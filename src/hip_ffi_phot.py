"""Unflagged fluxes independently extracted from TESSCut stamps."""
from hip_cutout import *
from hip_auxlikelihood import fixed,robust
from hip_groundcheck import BODIES,shape,phase
from scipy.ndimage import median_filter
def inputs(sec,extra=False):
    a=load(sec)
    tt=times(sec,a);u=tt-CEN[sec]
    im=a['FLUX'].astype(float);err=a['FLUX_ERR'].astype(float)
    exp=float(a['exposure'])*86400
    y,x=np.indices(im.shape[1:])
    rad=np.hypot(x-a['xc'],y-a['yc'])
    bad=~np.isfinite(im).all(axis=(1,2))
    code=a['QUALITY'].astype(int)
    ok=(code==0)&np.isfinite(tt)&(~bad)
    if sec==3 and extra:ok=(code&~128==0)&(tt<1382.535)&(~bad)&np.isfinite(tt)
    mask=rad<=2.
    med=np.median(im[ok&(abs(u)<1.1)],0) if (ok&(abs(u)<1.1)).any() else np.median(im[ok],0)
    main=np.unravel_index(med.argmax(),med.shape)
    print('target',sec,np.round([a['xc'],a['yc']],3),main[::-1],round(rad[main],2),'counts',ok.sum(),'neighbors',int(mask.sum()),flush=True)
    return tt[ok],im[ok],err[ok],exp,rad,np.flatnonzero(ok),code[ok]
def basic(sec):
    t,ff,err,exp,rad,idx,q=inputs(sec)
    sky=np.median(ff[:,rad>4.],1)
    im=ff-sky[:,None,None]
    f=im[:,rad<=2.].sum(1)
    e=np.sqrt(np.sum(err[:,rad<=2.]**2,1))
    return pd.DataFrame(dict(t=t,f=f,e=e,sky=sky,sec=sec,exp=exp,frame=idx,q=q))
def cover(t,sec):
    inc=np.ones(len(t),bool)
    for lab,(p,e,k,b,h)in BODIES.items():
        if lab=='outer' or (sec==3 and lab=='b'):continue
        inc&=abs(phase(t,p,e))>1.62*h/48.
    return inc
def measure(a,sec,key='f',span=.60,degree=1,mode='',red='reference',predict=False):
    exp=float(a.exp.iloc[0])
    ii=cover(a.t.to_numpy(),sec)&(abs(a.t-CEN[sec])<span)
    ii&=np.isfinite(a[key])&(a[key]>0)
    v=a[ii].copy()
    if len(v)<10:return
    t=v.t.to_numpy();x=t-CEN[sec];h=shape(t,'outer',exp=exp)
    if not np.any(h>.01):return
    grp=np.r_[0,np.cumsum(np.diff(t)>.20)]
    good=np.isin(grp,grp[h>.01])
    t=t[good];x=x[good];h=h[good];v=v.iloc[np.flatnonzero(good)]
    if (h<.05).sum()<5:return
    y=(v[key].to_numpy()/np.median(v[key])-1.)*1.e6
    sig=robust(np.diff(y))/np.sqrt(2.)
    s=np.full(len(t),sig)
    if sec==3:y+=shape(t,'b',exp=exp)*615.
    X=np.vander(x,degree+1,increasing=True)
    if mode:
        for k in mode.split('+'):
            z=v[k].to_numpy();z=(z-np.median(z))/np.std(z);X=np.c_[X,z]
    result,flat=fixed(t,y,X,s,h,ref=811.,red=red,out=True)
    result.update(sec=sec,key=key,span=span,deg=degree,mode=mode,red=red,n=len(t),
                  f0=np.median(v[key]),full=sum(abs(x)<=DUR/2)*exp/86400/DUR,
                  outside=len(t)-sum(h>0.),start=x[0]*24.,end=x[-1]*24.,maxdiff=np.diff(t).max()*1440)
    d=pd.DataFrame(dict(sec=sec,t=t,x=x,phase=x*24,flux=y,flat=flat,depth=h*811.,sky=v.sky.to_numpy(),err=s))
    return result,d
def first(secs):
    tab=[]
    for sec in secs:
        a=basic(sec)
        fit=measure(a,sec)
        if fit is None:continue
        r,d=fit
        d.to_csv(D/f's{sec}_basic.csv',index=False)
        print('first',sec,{k:round(r[k],3) for k in ['delta','depth','lo','hi','white','start','end','full','maxdiff']},flush=True)
        tab.append(r)
    if tab:pd.DataFrame(tab).to_csv(D/'basic.csv',index=False)
if __name__=='__main__' and 'first'in sys.argv:first([int(i)for i in sys.argv if i.isdecimal()])

