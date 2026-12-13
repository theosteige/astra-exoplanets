"""S97 cross-check: slide the early transit template over the other times in the sector."""
from hip_fast import *
from hip_qlp import Q
def data97(src,field):
    if src=='fast':
        with np.load(P/'s0097_fast.npz') as z:
            t,q,f=[z[k].astype(float) for k in ('TIME','QUALITY',field)]
    elif src=='qlp':
        with fits.open(Q/'qlp/s0097.fits') as z:
            t,q,f=[z[1].data[k].astype(float) for k in ('TIME','QUALITY',field)]
    elif src=='native':
        h=native(97)
        t,q,f=[h[k].astype(float) for k in ('TIME','QUALITY',field)]
        q=q.astype('i8')&~(4096|32768)
    ok=(q==0)&np.isfinite(t+f)&(f>0)&~others(t)
    return t[ok],f[ok]
def run(src,field,step=6):
    v=loadref()
    predicted=v.epoch-8*v.period
    t,f=data97(src,field)
    sec=max(20.,np.rint(np.median(np.diff(t))*86400))
    ic0=int(np.ceil((t.min()-predicted)*1440/step))
    ic1=int(np.floor((t.max()-predicted)*1440/step))
    ic=np.arange(ic0,ic1+1)
    grid=predicted+ic*step/1440
    a,b=np.searchsorted(t,np.stack([grid-.62,grid+.62]))
    # Evaluate the exact frozen quadratic-limb-darkening template at native cadence.
    units=86400/sec
    rows=[]
    for j,tc,lo,hi in zip(ic,grid,a,b):
        n=hi-lo
        if n<.45*units:continue
        x=t[lo:hi]-tc
        inside=(abs(x)<.12).sum()
        if inside<.08*units or n-inside<.25*units:continue
        y=(f[lo:hi]/np.median(f[lo:hi][abs(x)>.165])-1.)*1e6
        ok=abs(y)<max(12000.,6*mad(y))
        x,y=x[ok],y[ok]
        tr=-transit(x,v.period,v.k,v.b,v.durh/24.,exp=sec/86400,n=1)/(v.k**2*1e6)
        m=np.column_stack([np.ones(len(x)),x])
        d,s,e,u=compare(x,tr,y,m)
        rows.append(dict(offset_idx=j,t=tc,actual=(j==0),depth=d,err=e,nominal=s,z=d/e,noise=u,n=len(x),inside=(abs(x)<.12).sum(),coverage=inside/(.24*units)))
    g=pd.DataFrame(rows)
    g.to_parquet(OUT/f'slide_{src}_{field}.parquet',index=False)
    sel=g[g.actual].iloc[0]
    # The center of a trial window would have to be >0.62+0.14 d from the transit to be disjoint.
    h=g[abs(g.t-predicted)>.77]
    q=h[h.coverage>=.44]
    vals=dict(file=src,field=field,step_min=step,predicted=predicted,n=len(h),n_cov=len(q),d=sel.depth,err=sel.err,z=sel.z,scatter=mad(h.z),max_dip=h.z.max(),max_rise=-h.z.min(),max_cov=q.z.max(),time_dip=h.loc[h.z.idxmax(),'t'],time_rise=h.loc[h.z.idxmin(),'t'])
    print(pd.Series(vals).to_string(),flush=True)
    return vals
if __name__=='__main__':
    tests=[('fast','PDCSAP_FLUX'),('qlp','DET_FLUX'),('native','SAP_FLUX'),('fast','SAP_FLUX')]
    summary=pd.DataFrame([run(*t) for t in tests])
    summary.to_csv(OUT/'slide_scores.csv',index=False)

