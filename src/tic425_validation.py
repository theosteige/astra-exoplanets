"""Form nonoverlapping phase curves for statistical blend tests."""
from tic425_lock import *
from multi_contrast import pdf,save as curve_save
def bins(t,tag,degree=1,tmin=None,train=True,fac=1.65,width=3.,mode='pdc'):
    h=SimpleNamespace(M=.77,R=.729818,teff=4792.,secs=SECS);m=forecast().median(numeric_only=True)
    V=Path('data/validation')/str(t)
    if tmin is None:tmin=6 if t in [B,G] else 10
    arr=[];aux=[]
    # Preserve exact membership of main fit, including its known-planet mask.
    for s in windows4(0,'native'+('quad' if degree==2 else '')+('sap' if mode=='sap'else '')):
        dt=s.t-m.epoch-m.period*s.cy
        good=abs(dt)>.69*m.days
        X=s.X;sd=s.err
        if good.sum()<12:continue
        y=s.y-X@np.linalg.lstsq(X[good]/sd[good,None],s.y[good]/sd[good],rcond=None)[0]
        z=transit(dt,m.period,m.k,m.b,m.days,m.u,m.v,exp=s.dt,n=13)
        arr.append(pd.DataFrame(dict(t=dt,btjd=s.t,flux=y,sigma=sd,model=z,w=sd**-2.,sec=s.s,exp=s.dt)))
        if s.s in h.secs:aux.append(int(s.s))
    a=pd.concat(arr,ignore_index=True).sort_values('t').reset_index(drop=True)
    a.to_csv(V/f'phot_{tag}.csv',index=False)
    a=a[abs(a.t)<1.25*m.days].copy()
    # Use equal precision to match the scalar noise assumption.
    target=a.w.sum()/(m.days*2.50*1440/tmin)
    idx=np.floor((a.w.cumsum()-.5*a.w-a[a.t<0].w.sum())/target+.5).astype(int)
    def collapse(u):
        w=u.w/u.w.sum();t=u.t@w
        ex=np.sqrt(((u.t-t)**2+u.exp**2/12)@w*12)
        return dict(t=t,n=len(w),flux=1.+(u.flux@w)*1.e-6,model=u.model@w,sigma=u.w.sum()**-.5,width=ex,wt=u.w.sum())
    b=pd.DataFrame([collapse(v)for i,v in a.groupby(idx)])
    b=b[b.wt>.65*target].reset_index(drop=True)
    b.to_csv(V/f'fold_{tag}.csv',index=False)
    rawstd=((b.flux-1.)*1.e6-b.model).std()
    ootstd=b[abs(b.t)>.64*m.days].flux.std()*1.e6
    sigma=b.sigma.median()
    use=max(rawstd,ootstd,sigma)
    depth=m.depth
    ii=sorted(set(aux))
    info=dict(noise=rawstd,oot=ootstd,expected=sigma,use=use,period=m.period,duration=m.hours,epoch=m.epoch,
          depth=depth,nraw=len(a),nbin=len(b),exptime=b.width.median(),sectors=ii,photometry=sorted(map(int,a.sec.unique())),mode=mode,
          tic=t,M=h.M,R=h.R,teff=h.teff)
    (V/f'fit_{tag}.json').write_text(json.dumps(info,indent=1))
    print(t,tag,len(a),len(b),ii,np.round([rawstd,ootstd,sigma,depth,b.width.median()*1440],2),flush=True)
def contrast():
    f=next(Path(f'data/focused/{T}/fop').glob('*cz*.pdf'))
    with pdf.open(f)as d:
        q=d[0].get_drawings()
        xx=np.array([q[j]['rect'].x0 for j in range(8,15)])
        yy=np.array([q[j]['rect'].y0 for j in range(16,23)])
        assert np.std(np.diff(xx))<.01 and np.std(np.diff(yy))<.01
        pts=[]
        for v in q[2:8]:
            r=v['rect'];assert len(v['items'])==8
            pts.append([(.5*(r.x0+r.x1)-xx[0])/(xx[-1]-xx[0])*3.,(.5*(r.y0+r.y1)-yy[0])/(yy[-1]-yy[0])*6.])
        a=np.array(pts)
        print('SOAR I markers',a.round(4).T)
        curve_save(T,'soar',np.vstack(([[0.,0.],[.05,0.]],np.c_[a[:,0],np.maximum(0.,a[:,1]-.25)])))
if __name__=='__main__':
    contrast()
    bins(T,'main',tmin=8.)
    bins(T,'quad',degree=2,tmin=8.)
    bins(T,'fine',tmin=4.)
    bins(T,'sap',mode='sap',tmin=8.)
