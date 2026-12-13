"""Fixed core and neighbor-excluded apertures using measured TESS pixels."""
from tic425_aperture import *
V=Path('data/validation')/str(T)
def prepare(rule,degree=1,mask=False,th=8.,sky=False,omit94=False):
    m=body(0);out=[];pix={};meta=[]
    sectors=[s for s in SECS if s!=94 or not omit94]
    for s in sectors:
        v=weights(s,False)[rule,0]
        pix[str(s)]=np.argwhere((v.w!=0).reshape(v.raw.shape))[:,::-1].tolist()
        for k,cy,tc in events(s):
            if k:continue
            mode='motion'+('quad'if degree==2 else '')+('sky'if sky else '')
            q=make(s,cy,tc,False,rule,0,mode,0)
            assert q is not None
            inc=np.ones(len(q.t),bool)
            if mask:
                for h in models()[1:]:inc&=abs(delta(q.t,h.period,h.epoch))>.85*h.days
            # make() has already subtracted the two known model profiles.
            # Only out-of-event points inform the per-visit sky and motion fit.
            oo=inc&(abs(q.x)>.69*m.days)
            X=q.X;z=transit(q.x,m.period,m.k,m.b,m.days,m.u,m.v,exp=q.dt,n=13)
            a=np.linalg.lstsq(X[oo]/q.err[oo,None],q.y[oo]/q.err[oo],rcond=1.e-9)[0]
            y=q.y-X@a
            out.append(pd.DataFrame(dict(sec=s,cy=cy,t=q.x.astype(float),btjd=q.t.astype(float),flux=y,sigma=q.err,w=q.err**-2,model=z,exp=q.dt))[inc])
            meta.append(dict(s=s,cy=cy,raw=len(y),use=int(sum(inc)),oot=int(sum(oo)),npix=int(v.npix),leak_B=float(v.resp[1]),
                     depth_B=float(m.depth*1.e-6/v.resp[1]),rms=mad(y[oo]),noise=np.median(q.err)))
    tag=rule+('Q'if degree==2 else '')+('M'if mask else '')+('S'if sky else '')+('F'if th<6 else '')
    if omit94:tag+='94off'
    df=pd.concat(out,ignore_index=True).sort_values('t')
    df.to_csv(V/f'phot_{tag}.csv',index=False)
    a=df[abs(df.t)<1.25*m.days].copy()
    target=a.w.sum()/(m.days*2.50*1440/th)
    idx=np.floor((a.w.cumsum()-.5*a.w-a[a.t<0].w.sum())/target+.5).astype(int)
    def collapse(u):
        w=u.w/u.w.sum();t=u.t@w
        ex=np.sqrt(((u.t-t)**2+u.exp**2/12)@w*12)
        return dict(t=t,n=len(w),flux=1.+(u.flux@w)*1.e-6,model=u.model@w,sigma=u.w.sum()**-.5,width=ex,wt=u.w.sum())
    b=pd.DataFrame([collapse(vv)for i,vv in a.groupby(idx)])
    b=b[(b.wt>.65*target)].reset_index(drop=True)
    b.to_csv(V/f'fold_{tag}.csv',index=False)
    rawstd=((b.flux-1.)*1.e6-b.model).std();ootstd=b[abs(b.t)>.64*m.days].flux.std()*1.e6
    sigma=b.sigma.median();use=max(rawstd,ootstd,sigma)
    info=dict(noise=rawstd,oot=ootstd,expected=sigma,use=use,period=m.period,duration=m.hours,epoch=m.epoch,depth=m.depth,
              nraw=len(a),nbin=len(b),exptime=b.width.median(),sectors=sectors,photometry=sectors,mode=tag,
              tic=T,M=.77,R=.729818,teff=4792.,pixels=pix)
    (V/f'fit_{tag}.json').write_text(json.dumps(info,indent=1))
    pd.DataFrame(meta).to_csv(V/f'vis_{tag}.csv',index=False)
    print(tag,len(a),len(b),np.round([rawstd,ootstd,sigma,m.depth,b.width.median()*1440,np.median((1.-b.flux[abs(b.t)<.046])*1.e6)],2),flush=True)
def main():
    forecast()
    for rule in ['core','outer']:
        for d,mask,sky,th in [(1,False,False,8.),(2,False,False,8.),(1,True,False,8.),(1,False,True,8.),(1,False,False,4.)]:
            prepare(rule,d,mask,th,sky)
    f=np.loadtxt(V/'soar.csv',delimiter=',')
    f[:,1]=np.maximum(f[:,1]-.5,0.)
    np.savetxt(V/'loose.csv',f,delimiter=',',fmt='%.8f')
if __name__=='__main__':
    if 'omit94' in sys.argv:
        forecast()
        for rule in ['core','outer']:prepare(rule,mask=True,omit94=True)
    else:main()
