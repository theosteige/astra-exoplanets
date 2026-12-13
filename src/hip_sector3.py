"""Independent audit of the manual-exclude data in 2018. Never part of primary fit."""
from hip_check_controls import *
from hip_pixels import pixel_data
def s3():
    a=native(3)
    v=pd.read_csv(OUT/'first_native_fits.csv').query("label=='long' and field=='PDCSAP_FLUX' and extra==1").iloc[0]
    T=v.epoch-71*v.period
    tc=loadref().epoch-71*loadref().period
    # First continuous engineering stretch up to loss of fine point (bit 4).
    start=np.nanmin(a['TIME'])
    stop=a['TIME'][np.flatnonzero((a['QUALITY']&4)>0)[0]]
    keep=(a['QUALITY']==128)&(a['TIME']<stop)&(a['TIME']>=start)
    cad=a['CADENCENO'][keep];t=a['TIME'][keep]-T
    h=-transit(t,v.period,v.k,v.b,v.durh/24.)/(v.k**2*1.e6)
    gc=-transit(t+T-tc,loadref().period,loadref().k,loadref().b,loadref().durh/24.)/(loadref().k**2*1.e6)
    print('times',start,stop,T,tc,len(t),'predicted T14',v.durh,'end',T+v.durh/48.)
    meta=pd.read_csv(OUT/'comparison_3.csv')
    mat=[];ids=[]
    for tic in [HIP,*meta.tic]:
        if tic==HIP:y=a['SAP_FLUX'][keep]
        else:
            with np.load(IN/'controls'/'3'/f'{tic}.npz') as z:
                idx=np.minimum(np.searchsorted(z['CADENCENO'],cad),len(z['TIME'])-1)
                valid=(z['CADENCENO'][idx]==cad)&(z['QUALITY'][idx]==128)
                y=np.where(valid,z['SAP_FLUX'][idx].astype(float),np.nan)
        f=(y>0)&np.isfinite(y)
        if f.mean()<.965:continue
        yy=(np.interp(t,t[f],y[f])/np.nanmedian(y[f])-1.)*1.e6
        if mad(yy)>2.e4 or np.max(abs(yy))>6.e4:continue
        mat.append(yy);ids.append(tic)
    M=np.vstack(mat)
    assert ids[0]==HIP
    good=(np.std(M,axis=1)/np.std(np.diff(M,axis=1),axis=1)<2)
    good[0]=False
    med=np.median(M[good],axis=0)
    X=np.column_stack([np.ones_like(t),t])
    U=(M[good]/np.std(np.diff(M[good],axis=1),axis=1)[:,None])
    eig,vec=np.linalg.eigh(U@U.T)
    comps=(vec[:,::-1].T@U)[:5].T
    xy=np.column_stack([a[k][keep]-np.nanmedian(a[k][keep]) for k in ('MOM_CENTR1','MOM_CENTR2')])
    Y=[('raw',M[0]),('median',med),('sub',M[0]-med)]
    cube,_,ap,wh=pixel_data(3)
    yy,xx=np.indices(ap.shape);rr=np.hypot(xx-(wh['CRPIX1']-1),yy-(wh['CRPIX2']-1))
    for label,mask in [('ap',ap),('r15',rr<1.5),('r20',rr<2.),('r25',rr<2.5),('r30',rr<3.),('r35',rr<3.5)]:
        flux=cube[keep][:,mask].sum(1)
        Y.append((label,(flux/np.median(flux)-1.)*1.e6))
    categories=[('linear',X),('const',X[:,:1]),('curve',np.c_[X,t*t]),('xy',np.c_[X,xy]),('xy2',np.c_[X,xy,xy**2,xy[:,0]*xy[:,1]]),('pc3',np.c_[X,comps[:,:3]]),('pc5',np.c_[X,comps])]
    ctrl=[]
    for id,y in zip(ids,M):
        for nm,A in categories[:4:2]+[categories[-2]]:
            d,s,e,n=compare(t,h,y,A)
            ctrl.append(dict(id=id,basis=nm,dep=d,white=s,robust=e,z=d/e,noise=n))
    ctrl=pd.DataFrame(ctrl);ctrl.to_csv(OUT/'s3_stars.csv',index=False)
    rows=[];ts=dict(cad=cad,time=t+T,dt=t,h=h,gc=gc,f=M[0],median=med,x=xy[:,0],y=xy[:,1])
    for name,y in Y:
        for label,A in categories:
            d,s,e,n=compare(t,h,y,A);d2,s2,e2,_=compare(t,gc,y,A)
            q=ctrl[(ctrl.id!=HIP)&(ctrl.basis==label)]
            neg=(q.z>=d/e).sum() if len(q)>0 else np.nan
            rows.append(dict(phot=name,basis=label,depth=d,white=s,robust=e,z=d/e,clean=d2,e_clean=e2,noise=n,stronger=neg,compared=len(q)))
            ts[name+'_'+label]=project(y+d*h,A)-d*h
    res=pd.DataFrame(rows);res.to_csv(OUT/'s3_models.csv',index=False)
    pd.DataFrame(ts).to_csv(OUT/'s3_window.csv',index=False)
    print(res[(res.phot=='raw')|((res.basis=='xy')|(res.basis=='linear'))].round(1).to_string(index=False))
    # Scan over time offsets, purely for diagnosing systematic/possible timing departures.
    out=[]
    for name,y in Y[:4]+Y[6:7]:
        for label,A in categories[:6]:
            for delta in np.arange(-150.,120.01,2.):
                g=-transit(t-delta/1440,v.period,v.k,v.b,v.durh/24.)/(v.k**2*1.e6)
                d,s,e,n=compare(t,g,y,A)
                out.append(dict(phot=name,basis=label,dt=delta,dchi=(d/s)**2*np.sign(d),depth=d,robust=e))
    scans=pd.DataFrame(out)
    scans.to_csv(OUT/'s3_scan.csv',index=False)
    print(scans.loc[scans[scans.phot=='raw'].groupby('basis').dchi.idxmax()].round(1).to_string(index=False))
if __name__=='__main__':s3()
