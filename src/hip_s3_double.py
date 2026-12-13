"""Test the overlapping transit of planet b and the outer ephemeris during attitude tests.
The two templates are taken from other sectors, not optimized on the sector-3 data.
"""
from hip_sector3 import *
def joint():
    a=pd.read_csv(OUT/'s3_window.csv')
    h=a.h.to_numpy();hc=a.gc.to_numpy()
    t=a.time.to_numpy();dt=a.dt.to_numpy();x=a.x.to_numpy();y=a.y.to_numpy()
    b=pd.read_csv(OUT/'first_native_fits.csv').query("label=='b'").iloc[0]
    B0=b.epoch-b.period
    hb=-transit(t-B0,b.period,b.k,b.b,b.durh/24.)/(b.k*b.k*1.e6)
    hbgeom=-transit(t-B0,b.period,.0235,.68,b.durh/24.)/(.0235**2*1.e6)
    linear=np.column_stack([np.ones_like(t),dt])
    good=(np.hypot(x,y)<.024)
    rows=[];ts=dict(t=t,h=h,hb=hb,keep=good)
    # Common-mode basis from other stars is independent of the target transit.
    tab=pd.read_csv(OUT/'comparison_3.csv');mat=[]
    for tic in tab.tic:
        with np.load(IN/'controls'/'3'/f'{tic}.npz') as z:
            idx=np.minimum(np.searchsorted(z['CADENCENO'],a.cad),len(z['TIME'])-1)
            valid=(z['CADENCENO'][idx]==a.cad)&(z['QUALITY'][idx]==128)
            f=np.where(valid,z['SAP_FLUX'][idx].astype(float),np.nan)
        ok=(f>0)&np.isfinite(f)
        if ok.mean()<.965:continue
        yy=(np.interp(t,t[ok],f[ok])/np.nanmedian(f[ok])-1)*1.e6
        if mad(yy)>2.e4 or max(abs(yy))>6.e4 or np.std(yy)/np.std(np.diff(yy))>=2:continue
        mat.append(yy/np.std(np.diff(yy)))
    Z=np.array(mat);eig,vec=np.linalg.eigh(Z@Z.T);comps=(vec[:,::-1].T@Z)[:5].T
    g=a.f.to_numpy()
    for cut,m in [('all',np.ones_like(t,dtype=bool)),('small',good)]:
        for basis,X in [('linear',linear),('xy',np.c_[linear,x,y]),('xy2',np.c_[linear,x,y,x*x,x*y,y*y]),('med',np.c_[linear,a['median']]),('pc3',np.c_[linear,comps[:,:3]]),('pc5',np.c_[linear,comps]),('pccurve',np.c_[linear,comps[:,:3],dt**2]),('pcxy',np.c_[linear,comps[:,:3],x,y])]:
            for pred,gL,gB,k in [('four',h,hb,b.k),('clean',hc,hb,b.k),('altb',h,hbgeom,.0235)]:
                X1=np.c_[X,gB];X2=np.c_[X,gL]
                d,s,cl,_=compare(dt[m],gL[m],g[m],X1[m])
                db,sb,clb,_=compare(dt[m],gB[m],g[m],X2[m])
                dfix,_,efix,_=compare(dt[m],gL[m],g[m]+gB[m]*(k*k*1.e6),X[m])
                corr=np.corrcoef(project(gB[m],X[m]),project(gL[m],X[m]))[0,1]
                rows.append(dict(cut=cut,n=m.sum(),basis=basis,pred=pred,depthL=d,errL=cl,zL=d/cl,depB=db,errB=clb,zB=db/clb,fixL=dfix,efix=efix,corr=corr))
                if pred=='four':
                    w=np.linalg.lstsq(X[m],(g+db*gB+d*gL)[m],rcond=None)[0]
                    ts[cut+'_'+basis]=g-X@w
                    ts[cut+'_'+basis+'_model']=-db*gB-d*gL
    res=pd.DataFrame(rows);res.to_csv(OUT/'s3_two.csv',index=False)
    pd.DataFrame(ts).to_csv(OUT/'s3_two_lc.csv',index=False)
    print(res[(res.pred=='four')].round(2).to_string(index=False))
if __name__=='__main__':joint()
