"""Compare the fixed transit template against stars on the same detector at matched spacecraft cadences."""
from hip_phot import *
from scipy.stats import spearmanr
def transit_template(sec,ref=None,dd=None):
    # Use fit to quality-zero PDC events, including to predict the unused sector 97 window.
    if ref is None:ref=loadref()
    t=native(sec)['TIME']
    T=ref.epoch+round((MID[sec]-ref.epoch)/ref.period)*ref.period
    z=-transit(np.where(np.isfinite(t),t-T,10.),ref.period,ref.k,ref.b,ref.durh/24. if dd is None else dd)/(ref.k**2*1e6)
    return t,T,z
def loadref():
    q=pd.read_csv(OUT/'first_native_fits.csv')
    return q[(q.label=='long')&(q.field=='PDCSAP_FLUX')&(q.extra==0)].iloc[0]
def get_stars(sec,span=.62):
    t,T,h=transit_template(sec)
    obj=native(sec);cad=obj['CADENCENO'];m=(abs(t-T)<span)&~others(t)
    # Same timestamps and correct valid science intervals as for the target.
    ok=valid(obj['QUALITY'],sec,'scattered')
    m&=ok&np.isfinite(obj['SAP_FLUX'])
    groups=np.cumsum(np.r_[0,np.diff(t[m])>.25])
    cut=np.isin(groups,np.unique(groups[abs(t[m]-T)<.13]));m[np.flatnonzero(m)[~cut]]=False
    meta=pd.read_csv(OUT/f'comparison_{sec}.csv')
    tab=[];cads=cad[m]
    for r in meta.itertuples():
        with np.load(IN/'controls'/str(sec)/f'{r.tic}.npz') as z:
            idx=np.searchsorted(z['CADENCENO'],cads)
            if len(z['TIME'])<30:continue
            idx=np.minimum(idx,len(z['TIME'])-1)
            iscad=(z['CADENCENO'][idx]==cads)
            x={k:np.where(iscad,z[k][idx].astype(float),np.nan) for k in ['SAP_FLUX','PDCSAP_FLUX','SAP_BKG','QUALITY']}
        x.update(tic=r.tic,tmag=r.tmag,sep=r.sep)
        tab.append(x)
    main={k:obj[k][m].astype(float) for k in ['SAP_FLUX','PDCSAP_FLUX','SAP_BKG','QUALITY']}
    main.update(tic=HIP,tmag=header(sec)['TESSMAG'],sep=0.)
    return t[m]-T,h[m],cads,[main]+tab
def project(y,X):
    return y-X@np.linalg.lstsq(X,y,rcond=None)[0]
def compare(t,h,y,X):
    # Descriptive per-point and cluster-sandwich errors in 30 min blocks.
    z=project(y,X);g=project(h,X);de=-np.dot(z,g)/np.dot(g,g)
    resid=z+de*g
    sig=mad(np.diff(resid))/np.sqrt(2.)
    d=1./np.sqrt(g@g)
    sig0=sig*d
    err=[]
    for offset in [0,.003,.007,.011,.015,.019]:
        k=np.floor((t-t.min()+offset)*48).astype(int)
        sums=np.bincount(k,weights=resid*g)
        err.append(np.linalg.norm(sums)*d*d)
    return de,sig0,max(sig0,float(np.median(err))),sig
def robust_matrix(t,h,tab,sec,field):
    M=[];summary=[];oot=(abs(t)>.165)
    X=np.column_stack([np.ones_like(t),t])
    for r in tab:
        y=r[field];v=(y>0)&np.isfinite(y)
        if sec!=97 and field=='PDCSAP_FLUX':v&=(r['QUALITY']==0)
        if v.mean()<.8 or v[h>.6].mean()<.65:continue
        f=np.interp(t,t[v],y[v])
        yn=(f/np.median(f[oot])-1)*1.e6
        # Reject extremes, never fill them with a dip template.
        noise=mad(np.diff(yn))/np.sqrt(2.)
        if noise<30:continue
        guess=yn-X@np.linalg.lstsq(X[oot],yn[oot],rcond=None)[0]
        use=v&(abs(guess-np.median(guess))<12*max(noise,mad(guess)))
        if use.mean()<.78:continue
        z=np.interp(t,t[use],yn[use])
        d,e,cl,sc=compare(t[use],h[use],z[use],X[use])
        base=z-X@np.linalg.lstsq(X[oot],z[oot],rcond=None)[0]
        summary.append(dict(sec=sec,field=field,tic=r['tic'],sep=r['sep'],tmag=r['tmag'],frac=use.mean(),depth=d,err=e,robust=cl,snr=d/e,csnr=d/cl,noise=sc,red=mad(base[oot])/sc))
        M.append(base)
    return pd.DataFrame(summary),np.array(M)
def run():
    rows=[];out=[]
    for sec in [97,107,108,30]:
        t,h,cad,tab=get_stars(sec)
        for field in (['SAP_FLUX','PDCSAP_FLUX'] if sec!=97 else ['SAP_FLUX']):
            table,M=robust_matrix(t,h,tab,sec,field)
            assert table.tic.iloc[0]==HIP
            rows.append(table)
            ix=(table.tic!=HIP)&(table.red<3.)&(table.frac>.90)
            if ix.sum()<20:ix=(table.tic!=HIP)&(table.red<5.)
            q=table[ix]
            median=np.median(M[ix],axis=0)
            m=abs(t)>.165
            X=np.column_stack([np.ones_like(t),t])
            mdep,me,mce,_=compare(t,h,median,X)
            dep,er,cer,_=compare(t,h,M[0]-median,X)
            # Standardize each comparison star using out-of-transit noise. Train
            # target trends on out-of-transit samples, then predict through transit.
            arr=M[ix]/q.noise.to_numpy()[:,None]
            eig,basis=np.linalg.eigh(arr[:,m]@arr[:,m].T)
            comps=(basis[:,::-1].T@arr)[:5].T
            estimates={}
            for n in [1,3,5]:
                A=np.column_stack([X,comps[:,:n]])
                w=np.linalg.lstsq(A[m],M[0,m],rcond=None)[0]
                corrected=M[0]-A@w
                val=compare(t,h,corrected,X)
                estimates[f'pc{n}']=val[0]
                if n==3:corr=corrected
            v=table.iloc[0]
            out.append(dict(sec=sec,field=field,compared=len(table)-1,nctrl=len(q),target=v.depth,err=v.err,cl=v.robust,csnr=v.csnr,ctrlmax=q.csnr.max(),ctrlmin=q.csnr.min(),above=(q.csnr>=v.csnr).sum(),aboveall=(table.csnr>v.csnr).sum(),median_depth=mdep,median_err=mce,subtract=dep,suberr=cer,**estimates))
            pd.DataFrame(dict(cad=cad,trel=t,h=h,y=M[0],median=median,pcs=corr)).to_csv(OUT/f'ctrl_lc_{sec}_{field}.csv',index=False)
    s=pd.DataFrame(out);s.to_csv(OUT/'comparison_summary.csv',index=False)
    pd.concat(rows,ignore_index=True).to_parquet(OUT/'controls.parquet',index=False)
    print(s.round(1).to_string(index=False))
if __name__=='__main__':run()
