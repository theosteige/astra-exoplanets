"""Are single-site sampling or shared-night variations implicated?
Other TKS HIRES stars provide diagnostics only. No zero point is subtracted by default.
"""
from hip_rv_scan import *
def scale(y,eps=1.e-10):
    return max(1.4826*np.nanmedian(abs(y-np.nanmedian(y))),eps)
def controls():
    v=pd.read_parquet(RV/'tks20.parquet').query("Inst=='HIRES'").copy()
    cat=pd.read_parquet(RV/'tks20_f.parquet')
    v['date']=v.Date.str[:10];v['t']=v.BJD-2457000.
    out=[]
    for key,d in v[(v.TKS!='HIP8152')&np.isfinite(v.RVel+v.e_RVel+v.SHK)].groupby('TKS'):
        d=d.copy()
        if len(d)<14 or d.date.nunique()<12:continue
        a=cat[(cat.TKS==key)&cat.Per.notna()&cat.T0.notna()]
        t=d.t.values;y=d.RVel.values
        if np.ptp(t)<40:continue
        # Suppress trends and subtract fitted Fourier terms at each reported period.
        vtime=(t-t.mean())/np.ptp(t)
        X=[np.ones_like(t),vtime]
        for k in a.itertuples():
            th=(t-k.T0)*2.*np.pi/k.Per
            X.extend([np.sin(th),np.cos(th)])
            if k.e>.15:X.extend([np.sin(2*th),np.cos(2*th)])
        X=np.column_stack(X)
        if len(t)<3*X.shape[1]:continue
        w=1./(d.e_RVel.values**2+2.**2)
        for _ in range(4):
            p=np.linalg.pinv(X*np.sqrt(w[:,None]))
            r=y-X@(p@(np.sqrt(w)*y))
            sv=scale(r,1.)
            w=1./(d.e_RVel.values**2+sv**2+r**2/6.)
        h=np.sum(X*p.T*np.sqrt(w[:,None]),axis=1)
        d['res']=r/np.maximum(.35,1.-h)
        d['scat']=scale(d.res.values,1.)
        d['sz']=(d.SHK-d.SHK.median())/scale(d.SHK.values,.00075)
        d['h']=h
        out.append(d[['date','TKS','t','res','scat','sz','h']].groupby(['TKS','date']).median().reset_index())
    c=pd.concat(out,ignore_index=True)
    c.to_parquet(OUT/'keck_controls.parquet',index=False)
    nightly=[]
    for night,r in c.groupby('date'):
        uc=r[(r.h<.55)&(r.scat<7.)]
        n=len(uc)
        good=uc[abs(uc.res/uc.scat)<4.]
        w=1./good.scat.values**2
        if len(good)<2:continue
        val=np.average(good.res,weights=w)
        nightly.append(dict(date=night,nhost=len(r),nquiet=n,ctrl_shk=np.median(r.sz),ctrl_med=np.median(uc.res),ctrl_wt=val,ctrl_se=1./np.sqrt(w.sum()),ctrl_z=np.median(uc.res/uc.scat)))
    n=pd.DataFrame(nightly)
    hip=v[v.TKS=='HIP8152'].dropna(subset=['RVel']).copy()
    assert hip.date.is_unique
    n=hip[['date','Date']].merge(n,on='date',how='left')
    return n
def activity_fit(t,X,y,p=FR['L'][0]):
    s0=np.linalg.lstsq(X,y,rcond=None)[0];r=y-X@s0
    th=2.*np.pi*(t-FR['L'][1])/p
    M=np.c_[X,-np.sin(th),np.cos(th)]
    z=np.linalg.lstsq(M,y,rcond=None)[0]
    rx=y-M@z
    df=len(rx)-M.shape[1]
    frac=1.-rx@rx/(r@r)
    power=stats.f.sf(frac/(1.-frac)*df/2.,2,df)
    return dict(frac=frac,p_raw=power,amp=np.linalg.norm(z[-2:]),along=z[-2],across=z[-1],phase=np.arctan2(z[-1],z[-2])/(2*np.pi))
def cases():
    a=data()
    h=controls()
    k=a[a.inst=='HIRES'].merge(h,on='date',how='left')
    assert len(k)==94 and k.Date.notna().all()
    # Approximate observing geometry at start of exposure. LST in degrees.
    jd=pd.DatetimeIndex(k.Date).to_julian_date().to_numpy()
    ha=(280.46061837+360.98564736629*(jd-2451545.)-155.4783-26.2093+180.)%360.-180.
    lat=np.deg2rad(19.826)
    dec=np.deg2rad(-18.4014)
    k['hour']=ha/15.
    k['airmass']=1./(np.sin(lat)*np.sin(dec)+np.cos(lat)*np.cos(dec)*np.cos(np.deg2rad(ha)))
    k['ut']=((jd+.5)%1.)*24.
    k['yearcos']=np.cos(2.*np.pi*k.t/365.25)
    k['yearsin']=np.sin(2.*np.pi*k.t/365.25)
    k['date0']=(k.t-2200.)/365.25
    k['phaseL']=rvwave(k.t.to_numpy(),*FR['L'])
    k['phase26']=rvwave(k.t.to_numpy(),26.06,2200.)
    k['phase122']=rvwave(k.t.to_numpy(),122.26,2200.)
    k['pub_change']=k.shk20-k.shk
    k.to_csv(OUT/'keck_diagnostics.csv',index=False)
    print('other TKS hosts with same date',k.nhost.notna().sum(),'median',k.nhost.median(),'median quiet',k.nquiet.median(),'airmass',k.airmass.min(),k.airmass.max(),flush=True)
    cases={'flat':[],'time':['date0'],'season':['date0','yearcos','yearsin'],'ut':['ut'],'ctrl':['ctrl_shk'],'geo':['hour','airmass','ut','yearcos','yearsin'],'err':['err'],'obs':['hour','airmass','ut','date0','yearcos','yearsin','err'],'obsctrl':['hour','airmass','ut','date0','yearcos','yearsin','err','ctrl_shk'],'s16':['shk'],'s20':['shk20'],'all':['hour','airmass','ut','date0','yearcos','yearsin','err','ctrl_shk','ctrl_wt'],'ctrlrv':['ctrl_wt'],'ctrlmed':['ctrl_med'],'Lactivity':['shk','shk20','ctrl_shk','ctrl_wt','ut','yearcos','yearsin']}
    rows=[];rvs=[]
    for name,cols in cases.items():
        for target in ['shk20','shk','pub_change','ctrl_shk','ctrl_wt','err','hour','ut','airmass']:
            if target in cols:continue
            z=k.dropna(subset=[target]+cols);t=z.t.values;y=z[target].values
            X=np.column_stack([np.ones(len(t))]+[z[j].values for j in cols])
            for period in [40.753401,26.061,122.26,365.25/9.]:
                rows.append(dict(model=name,target=target,per=period,n=len(z),**activity_fit(t,X,y,period)))
        for ins in ['all','HIRES']:
            u=a.merge(k[['t','Date','ctrl_shk','ctrl_wt','ctrl_med','airmass','hour','ut','date0','yearcos','yearsin']],on='t',how='left')
            if ins=='HIRES':u=u[u.inst=='HIRES']
            new={}
            for col in cols:
                val=u[col].to_numpy().copy();m=(u.inst=='HIRES').to_numpy()&np.isfinite(val)
                z=(val-np.median(val[m]))/np.std(val[m])
                new[col]=np.where(m,z,0.)
            for pl in ['bcL','bcLs']:
                rvs.append(dict(sample=ins,planets=pl,**statsrow(u,pl,case=name,add=new)))
    results=pd.DataFrame(rows)
    results.to_csv(OUT/'keck_s_period.csv',index=False)
    models=pd.DataFrame(rvs)
    models.to_csv(OUT/'keck_rv_diagnostics.csv',index=False)
    print(results.query("per==40.753401 and target=='shk20'")[['model','n','frac','p_raw','along','across','phase']].round(5).to_string(index=False))
    print(models.query("planets=='bcL' and sample=='all'")[['case','L','se_L','deltaLL']].round(3).to_string(index=False))
    cols=['shk','shk20','ctrl_wt','ctrl_shk','err','ut','hour','airmass','yearcos','yearsin','date0','phaseL']
    print(k[cols].corr('spearman')[['shk20','shk','phaseL']].round(3))
if __name__=='__main__':cases()
