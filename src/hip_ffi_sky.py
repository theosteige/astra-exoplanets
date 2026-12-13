"""TESSCut rerun with column-sensitive sky estimated using outer pixels.
No sky or pointing regression is trained on data in any of the transits.
Only the outer-pixel residual level and gradient use in-transit images.
"""
from hip_ffi_pld import *
secs=[30,97,107,108]
def model(a):
    rad=a['rad'];y,x=np.indices(rad.shape)
    ok=(rad>4.)&(np.abs(a['avg'])<20.)
    med=a['med'];use=a['train']&(med<np.quantile(med[a['train']],.995))
    ref=np.median(med[use])
    sky=med-ref
    # Pixel-wise sensitivity, allowing a different intercept and scatter.
    j=a['r'][:,ok]
    A=np.c_[np.ones(use.sum()),sky[use]]
    p=j[use]
    w=np.ones_like(p)
    for i in range(4):
        atw=A.T[:,:,None]*w
        lhs=np.einsum('abc,bd->cad',atw,A)
        rhs=np.einsum('abc,bc->ca',atw,p)
        c=np.linalg.solve(lhs,rhs[:,:,None])[:,:,0]
        r=p-A@c.T
        scatter=np.maximum(np.median(abs(r),axis=0)*1.4826,1.)
        w=np.minimum(1.,(4.*scatter)/(abs(r)+1.e-12))
    # Reconstruct slope with a robust independent column term and one
    # field-wide y slope. A y-linear term is later refit for each frame.
    tx=x[ok];ty=y[ok]-6
    sy=0.
    for i in range(8):
        beta=np.array([np.median((c[:,1]-sy*ty)[tx==i])for i in range(rad.shape[1])])
        r=c[:,1]-beta[tx]
        sy=np.median(r[ty!=0]/ty[ty!=0])
    assert np.isfinite(beta).all()
    field=(beta[None,:]+(y-6)*sy)
    # Robust per-frame plane, protecting against outlier pixels.
    pos=np.stack((np.ones(rad.shape),(x-6)/6.,(y-6)/6.),axis=2)
    z=pos[ok];v=j-sky[:,None]*field[ok]
    o=v@np.linalg.pinv(z).T
    for i in range(3):
        res=v-o@z.T
        scale=np.maximum(1.4826*np.median(abs(res),axis=1),1.)
        w=np.minimum(1.,(3.*scale[:,None])/(abs(res)+1.e-12))
        m=(w@np.einsum('ka,kb->kab',z,z).reshape(len(z),9)).reshape(len(sky),3,3)
        o=np.linalg.solve(m,((w*v)@z)[:,:,None])[:,:,0]
    corr=(o@pos.reshape(-1,3).T).reshape(a['r'].shape)+sky[:,None,None]*field
    table=pd.DataFrame(dict(sec=a['sec'],column=np.arange(len(beta)),slope=beta,vertical=sy,reference=ref,blank=ok.sum(0)))
    return dict(a,plane=corr,d=o),table
def cut(df,kind='both'):
    ok=df.good.copy()
    if kind.startswith('peer') and df.sec.iloc[0]!=30:
        s=int(df.sec.iloc[0]);ctrl=pd.read_parquet(D/f'pointing_{s}_20s.parquet')
        t=ctrl.t.to_numpy()
        if kind=='peerflag':bad=(ctrl.quality.to_numpy()&128)>0
        else:
            z=abs(ctrl.median_z.to_numpy())*np.sqrt(2.*ctrl.valid.to_numpy()/np.pi)
            bad=z>float(kind[4:])/10.
        c=np.r_[0,np.cumsum(bad)]
        v=df.t.to_numpy()
        left=np.searchsorted(t,v-100./86400.)
        right=np.searchsorted(t,v+100./86400.)
        ok&=(right-left>=7)&(c[right]==c[left])
    if kind in ['both','motion']:ok&=df.motion_distance<=df.motion_distance[df.train].quantile(.995)
    if kind in ['both','sky500']:ok&=df.sky<=500.
    return ok.to_numpy()
def do(s):
    a,coeff=model(frame_data(s))
    coeff.to_csv(D/f'column_model_{s}.csv',index=False)
    base=analyze(a,'plane',full=True)
    keys=['raw25','pld25','mom25','pld20','pld30','pld025','pldl25','pldw25']
    h=shape(a['t'],'outer',exp=a['exp'])
    d=analyze(a,'plane',mag=811.*h,full=True)
    base.to_parquet(D/f'ffi_{s}_column.parquet',index=False)
    rows=[]
    for kind in ['both','sky500','motion','none']:
        mask=cut(base,kind)
        for k in keys if kind=='both' else ['pld25']:
            u=(1.-d[k]/base[k]).to_numpy()*1.e6
            scale=(u[mask]@h[mask])/(811.*(h[mask]@h[mask]))
            r,z=measure(base[mask],s,k)
            r.update(kind=kind,nused=mask.sum(),nrej=sum(~mask),ninside=np.sum(mask&(h>0)),scale=scale,
                        maxerr=np.abs((z.flat+z.depth).to_numpy()).max(),resid_std=np.std(z.flat+z.depth))
            rows.append(r)
            if k=='pld25' and kind=='both':z.to_csv(D/f'column_event_{s}.csv',index=False)
    b=pd.DataFrame(rows)
    b.to_csv(D/f'column_test_{s}.csv',index=False)
    print(b[b.key=='pld25'][['sec','kind','nused','ninside','depth','lo','hi','scale','resid_std','maxerr','white','delta']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    for s in secs:do(s)
