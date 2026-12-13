"""Evaluate the TIC 197591675, 39.865 d discovery predictions without retiming."""
from tic197_train import *
from hip_auxlikelihood import fixed,basis,robust
import sys
def select(sec,field,cyan=None,span=.65,flags=0):
    cy=test_cycles[sec]if cyan is None else cyan
    dat=qlp(TIC,sec)
    mid=T0+cy*PR
    t=dat['TIME'];x=t-mid
    f=dat[field]
    clean=(dat['QUALITY']==0) if flags==0 else np.ones(len(t),bool)
    ok=clean&np.isfinite(t+f)&(f>0.)
    h=np.flatnonzero(ok&(abs(x)<span))
    dt=(1800. if sec<27 else (600. if sec<56 else 200.))/86400.
    info=dict(sec=sec,field=field,cycle=cy,pred=mid,begin=np.nanmin(t),end=np.nanmax(t),nlocal=len(h),flags=flags,
         nall=np.sum((abs(x)<TOT/2)),nclean=np.sum((abs(x)<TOT/2)&ok),nearest=np.nanmin(abs(x[ok]))*24.,dt=dt)
    if len(h)<18 or min(abs(x[h]))>.10:return info,None
    seg=np.split(h,np.flatnonzero(np.diff(t[h])>.25)+1)
    i=min(seg,key=lambda j:min(abs(x[j])))
    norm=np.median(f[i])
    y=(f[i]/norm-1.)*1.e6
    scatter=robust(np.diff(y))/np.sqrt(2.)
    if len(i)<15 or min(abs(x[i]))>.09 or not scatter>0:return info,None
    info.update(n=len(i),first=24*x[i[0]],last=24*x[i[-1]],white=scatter,mean=norm)
    return info,SimpleNamespace(n=len(i),t=t[i],x=x[i],y=y,s2=np.ones(len(i))*scatter**2,sec=sec,cy=cy,ap=field,exptime=dt)
def trap(s):
    dx=s.x[:,None]+s.exptime*(np.arange(31)-15.)/31.
    return np.clip((.5*TOT-np.abs(dx))*(24.*4.),0.,1.).mean(1)
def predict(s,degree=1,n=1536):
    w=Visits('197',ns=9,record=SimpleNamespace(P0=PR,E0=T0,s=[s],x=s.x,cy=np.full(s.n,s.cy),s2=s.s2,y=s.y,X=basis(s.t)))
    d=pd.read_parquet(OUT/'pdc_344003.parquet')
    g=np.random.default_rng(728145)
    ids=np.searchsorted(np.cumsum(softmax(d.logwt.to_numpy())),(np.arange(n)+g.random(n))/n)
    M=np.column_stack([s.y-w.curve(a.epoch,a.period,a.k,a.b,a.a,a.e,a.om,a.u,a.v) for a in d.iloc[ids].itertuples()])
    out=[]
    ll=[]
    for amp,rho in grid():
        c,f=projector(s.t,basis(s.t,degree),s.s2**.5,amp,rho)
        B=f(np.column_stack([s.y,M]))
        y=B[:,0];model=B[:,1:]
        l=c-.5*y@y;b=y@model;h=np.sum(model*model,axis=0)
        ll.append(l)
        out.append([l+b*z-.5*h*z*z for z in (1.,.68)])
    odds=logsumexp(np.stack(out),axis=0)-logsumexp(ll)
    return odds,M
def check(sec,field,degree=1,flags=0):
    info,s=select(sec,field,flags=flags)
    if s is None or info['nclean']<2:return info,None
    g=trap(s);base=basis(s.t,degree)
    if not g.any():return info,None
    a,y=fixed(s.t,s.y,base,s.s2**.5,g,ref=1422.,out=True)
    b=fixed(s.t,s.y,base,s.s2**.5,g,ref=960.)
    odds,M=predict(s,degree)
    vals=logsumexp(odds,axis=1)-np.log(odds.shape[1])
    info.update(depth=a['depth'],dm=a['lo'],dp=a['hi'],snr=a['sc'],red=a['red_rms'],
       d1422=a['delta'],d960=b['delta'],dPhysical=vals[0],dPhysical68=vals[1],degree=degree)
    pd.DataFrame(dict(t=s.t,x=s.x,flux=s.y,base_removed=y,err=s.s2**.5,trap=g,phys=M.mean(1))).to_csv(OUT/f'pred_{sec}_{field}_{degree}_{flags}.csv',index=False)
    return info,odds
def summary_test(degree=1,flags=0,more=False):
    rows=[];bank={}
    for sec in test_cycles:
        core='KSPSAP_FLUX' if sec==28 else 'DET_FLUX'
        keys=[core,'SAP_FLUX']
        if more:keys+=[core+'_SML',core+'_LAG']+(['SYS_RM_FLUX'] if sec!=28 else [])
        for key in keys:
            r,l=check(sec,key,degree,flags)
            k=key.replace(core,'DET_FLUX')
            if l is not None:bank[k]=bank.get(k,0.)+l
            rows.append(r)
    tab=pd.DataFrame(rows)
    for k,v in bank.items():
        print('joint',k,logsumexp(v,axis=1)-np.log(v.shape[1]))
    tab.to_csv(OUT/f'predictions_{degree}_{flags}.csv',index=False)
    print(tab[[k for k in 'sec field pred begin end nall nclean nearest white depth dm dp snr d1422 d960 dPhysical dPhysical68'.split() if k in tab]].round(3).to_string(index=False))
if __name__=='__main__':
    if len(sys.argv)==1:summary_test()
    else:
        for arg in sys.argv[1:]:
            a,b=map(int,arg.split(':'));summary_test(a,b,True)

