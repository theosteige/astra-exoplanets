"""Fixed phase bins for TRICERATOPS sensitivity checks.
Estimate baseline with OOT cadences only, then bin by approximately equal
photon information. Do not use overlapping cadences twice.
"""
from tic197_fit import *
from hip_phot import transit
V=Path('data/validation/wt813')
def bins(tag,ap,order=1,span=.36,size=12,three=False):
    o=series(ap,span=span,members=(1,105,106) if three else SECS)
    m=pd.read_csv(JOINT/'main_summary.csv').set_index('param').med
    arr=[]
    for s in o.s:
        dt=s.t-m.epoch-m.period*s.cy
        good=abs(dt)>.096
        X=basis(dt,order)
        sd=np.sqrt(s.s2)*s.adj
        y=s.y-X@np.linalg.lstsq(X[good]/sd[good,None],s.y[good]/sd[good],rcond=None)[0]
        z=transit(dt,m.period,m.k,m.b,m.dur/24.,m.u,m.v,exp=s.exptime,n=9)
        arr.append(pd.DataFrame(dict(t=dt,btjd=s.t,flux=y,sigma=sd,model=z,w=sd**-2.,sec=s.sec,exp=s.exptime)))
    a=pd.concat(arr,ignore_index=True).sort_values('t').reset_index(drop=True)
    a.to_csv(V/f'phot_{tag}.csv',index=False)
    a=a[abs(a.t)<.18].copy()
    # Put the center of the transit close to the center of a bin.
    target=size/2300.**2
    index=np.floor((a.w.cumsum()-.5*a.w-a[a.t<0].w.sum())/target+.5).astype(int)
    def collapse(u):
        w=u.w/u.w.sum();t=u.t@w
        ex=np.sqrt(((u.t-t)**2+u.exp**2/12)@w*12)
        return dict(t=t,n=len(w),flux=1.+(u.flux@w)*1.e-6,model=u.model@w,sigma=u.w.sum()**-.5,width=ex,wt=u.w.sum())
    b=pd.DataFrame([collapse(v)for i,v in a.groupby(index)])
    b=b[b.wt>.65*target].reset_index(drop=True)
    b.to_csv(V/f'fold_{tag}.csv',index=False)
    rawstd=((b.flux-1.)*1.e6-b.model).std()
    ootstd=b[abs(b.t)>.09].flux.std()*1.e6
    sigma=b.sigma.median()
    use=max(rawstd,ootstd,sigma)
    depth=-a.model.min()
    info=dict(noise=rawstd,oot=ootstd,expected=sigma,use=use,period=m.period,duration=m.dur,epoch=m.epoch,
          depth=depth,nraw=len(a),nbin=len(b),exptime=b.width.median(),sectors=list(CYC),photometry=o.sec,ap=ap)
    (V/f'fit_{tag}.json').write_text(json.dumps(info,indent=1))
    print(tag,len(a),len(b),np.round([rawstd,ootstd,sigma,depth,b.width.median()*1440],2),flush=True)
if __name__=='__main__':
    bins('spoc','main',three=True)
    bins('main','main')
    bins('quad','main',order=2)
    bins('opt','opt')
    bins('fine','main',size=6)
    bins('long','main',span=.62)
    bins('rapid','rapid',size=10)
