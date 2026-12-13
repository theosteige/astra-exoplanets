"""Adversarial checks of spacecraft trends at the candidate times with public SPOC basis vectors.
Estimate coefficients on out-of-event data for the whole sector then measure the
event, and separately fit a local regression of the same vectors plus the transit.
"""
from hip_cbv import *
def cb(sec,fast):
    path=next(CB.glob(f'*-s{sec:04d}-*'+('_fast-cbv.fits' if fast else '_cbv.fits')))
    out=[]
    buf=path.read_bytes()
    with fits.open(io.BytesIO(buf)) as h:
        for k in [1,2]:
            assert fitscheck(h[k],buf)
            a=h[k].data
            u=np.column_stack([a[c] for c in h[k].columns.names if c.startswith('VECTOR_')])
            keep=(np.nanstd(u,axis=0)>0)
            out.append(u[:,keep].astype(float))
        assert np.array_equal(h[1].data['CADENCENO'],h[2].data['CADENCENO'])
        return a['CADENCENO'].copy(),h[1].data['GAP'].astype(bool),out
def robust(A,y):
    # Clipped regression with column normalization, weak ridge near rank loss only.
    mask=np.isfinite(y)
    for i in range(5):
        B=A[mask]
        beta=np.linalg.lstsq(B,y[mask],rcond=1.e-6)[0]
        r=y-A@beta
        mask=abs(r)<4.*mad(r)
    return beta,np.linalg.pinv(B.T@B,rcond=1.e-12)*mad(r)**2
def trial(sec,fast):
    a=readone(sec,HIP,fast);t=a['TIME'];q=a['QUALITY']
    cad,gap,(base,spike)=cb(sec,fast);assert np.array_equal(a['CADENCENO'],cad)
    flux=a['SAP_FLUX'].astype(float)
    e,p,k,b,d,u,v=baseline()
    t0=e+round((MID[sec]-e)/p)*p
    use=(q==0)&np.isfinite(t+flux)&(flux>0.)&~gap&np.isfinite(base).all(1)&np.isfinite(spike).all(1)&~others(t)
    fg=np.median(flux[use]);y=(flux/fg-1.)*1e6
    train=use&(abs(t-t0)>.21)
    X=np.c_[np.ones(len(t)),(t-np.nanmedian(t))/14.]
    tr0=[]
    for name in ['POS_CORR1','POS_CORR2','SAP_BKG']:
        z=a[name].astype(float);m=use&np.isfinite(z)
        x=np.interp(np.arange(len(z)),np.flatnonzero(m),z[m])
        tr0.append((x-np.median(x[m]))/np.std(x[m]))
    assert base.shape[1]==8
    cases={'sap':base[:,:0],'single4':base[:,:4],'single8':base,'spike':spike,
           'full8':np.c_[base,spike],'motion':np.stack(tr0,axis=1),
           'full_motion':np.c_[base,spike,np.stack(tr0,axis=1)]}
    cad0,x,h=cadence(sec,fast,'SAP_FLUX')
    i=np.searchsorted(cad,cad0);j=use[i]
    idx=i[j];x=x[j];h=h[j]
    assert len(idx)>100
    L=np.c_[np.ones(len(idx)),x]
    local=y[idx];keep=abs(project(local,L))<max(7.*mad(local),4800.)
    idx=idx[keep];x=x[keep];h=h[keep];L=L[keep]
    rows=[];series=dict(cadence=cad[idx],t=t[idx],dt=x,shape=h)
    for key,M in cases.items():
        A=np.column_stack([X,M])
        scales=np.sqrt(np.mean(A[train]**2,axis=0))
        A/=np.maximum(scales,1.e-10)
        beta,cov=robust(A[train],y[train])
        prediction=A[idx]@beta
        residual=y[idx]-prediction
        g=project(h,L);g/=g@g
        gain=(g@A[idx]);sig=np.sqrt(max(0.,gain@cov@gain))
        dep,s0,err,noise=compare(x,h,residual,L)
        # Local diagnostic allows unrestricted projection of the eclipse on modes.
        # Remove singular modes on this time interval. Report information left.
        Z=A[idx];Ui,S,VT=np.linalg.svd(Z,full_matrices=False)
        U=Ui[:,S>1.e-8*S[0]]
        retained=np.linalg.norm(project(h,U))/np.linalg.norm(project(h,L))
        loc,le,le2,sc=compare(x,h,y[idx],U)
        rows.append(dict(sec=sec,cadence=20 if fast else 120,method=key,n=len(x),ntrain=train.sum(),inside=(h>.5).sum(),
                          dep=dep,err=err,noise=noise,coeferr=sig,depth_pred=-g@prediction,z=dep/np.hypot(err,sig),
                          local=loc,locerr=le2,locz=loc/le2,retained=retained))
        series[key]=project(residual+dep*h,L)-dep*h
    pd.DataFrame(series).to_csv(COUT/(f'cbv_{sec}_{20 if fast else 120}.csv'),index=False)
    return rows
def run():
    rows=[]
    for sec,fast in [(30,False),(97,True),(107,False),(108,False),(107,True),(108,True)]:
        rows.extend(trial(sec,fast))
        print('done',sec,fast,flush=True)
    z=pd.DataFrame(rows);z.to_csv(OUT/'cbv_checks.csv',index=False)
    w=z[z.cadence==np.where(z.sec==97,20,120)]
    print(w.pivot(index='method',columns='sec',values='dep').round(1).to_string())
    print(w[w.method=='full8'][['sec','n','ntrain','dep','err','coeferr','z','local','locerr','locz','retained']].round(2).to_string(index=False))
if __name__=='__main__':run()

