"""Replace selected 2 min windows by alternative products, without duplicate photons."""
from hip_phot import *
from hip_other import P
from hip_qlp import Q
def target_segment(sec,source,field='PDCSAP_FLUX',span=.62,degree=1):
    lab='long';cy,e=next(tcenters(sec,lab))
    if source=='qlp':
        with fits.open(Q/f'qlp/s{sec:04d}.fits') as h:
            a=h[1].data
            t=a['TIME'].astype(float);q=a['QUALITY'].astype(int)
            f=a[field].astype(float);err=np.ones_like(f) # use empirical scatter below, catalogue errors unavailable
            cad=a['CADENCENO'].astype(int)
    elif source=='fast':
        with np.load(P/f's{sec:04d}_fast.npz') as a:
            t=a['TIME'];q=a['QUALITY'];f=a[field].astype(float);err=a[field+'_ERR'].astype(float)
            cad=a['CADENCENO']
    else:raise ValueError(source)
    m=(q==0)&np.isfinite(t+f+err)&(f>0)&(err>0)&(abs(t-e)<span)&(~others(t))
    t=t[m];f=f[m];err=err[m];q=q[m];cad=cad[m]
    groups=np.cumsum(np.r_[0,np.diff(t)>.25])
    ok=np.isin(groups,np.unique(groups[abs(t-e)<.14]))
    t=t[ok];f=f[ok];err=err[ok];cad=cad[ok];q=q[ok]
    if source=='fast':
        # Average 20s data on 2min cadence groups using only valid points.
        # Time assigned is the mean observation time within a group.
        a=pd.DataFrame(dict(cad=cad,t=t,y=f,v=err*err))
        s=a.groupby((a.cad-a.cad.iloc[0])//6).agg(t=('t','mean'),f=('y','mean'),v=('v','sum'),n=('v','size'),cad=('cad','first'))
        s=s[s.n>=3]
        t=s.t.values;f=s.f.values;err=np.sqrt(s.v.values)/s.n.values;cad=s.cad.values
        q=cad*0
    t0=t-e
    base=np.median(f[abs(t0)>.16]);y=(f/base-1.)*1.e6;er=err/base*1.e6
    X=np.column_stack([((t0-t0.mean())/span)**j for j in range(degree+1)])
    z=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
    noise=mad(np.diff(y))/np.sqrt(2.)
    if source=='qlp':er=np.full_like(y,noise)
    keep=abs(z)<max(7.*noise,3500.)
    return Segment(sec,cy,e,t[keep],y[keep],er[keep],X[keep],q[keep],cad[keep],f[keep],source+'_'+field,lab)
def replace(s,name,degree=1):
    ext=[]
    if 'hybrid' in name or 'fast' in name:
        secs=[97,107,108] if 'fast' in name else [97]
        field='SAP_FLUX' if 'sap' in name else 'PDCSAP_FLUX'
        for j in secs:ext.append(target_segment(j,'fast',field,degree=degree))
    elif 'qlp' in name:
        ext=[target_segment(97,'qlp','DET_FLUX' if 'qlpraw' not in name else 'SAP_FLUX',degree=degree)]
    for e in ext:s=[k for k in s if k.sec!=e.sec]+[e]
    s=sorted(s,key=lambda x:x.t[0])
    assert len(np.unique([v.sec for v in s]))==len(s)
    return s
if __name__=='__main__':
    rows=[]
    for n in ['hybrid','fast','fastsap','qlp','qlpraw']:
        seg=replace(getseg(field='SAP_FLUX' if 'sap' in n else 'PDCSAP_FLUX'),n)
        v,p=fit(seg);v.update(method=n)
        ev=per_event(seg,p)
        rows.append(v)
        ev.to_csv(OUT/f'{n}_events.csv',index=False)
    z=pd.DataFrame(rows);z.to_csv(OUT/'auxiliary_fits.csv',index=False)
    print(z[['method','n','epoch','period','k','b','durh','chi','dchi']].round(6).to_string(index=False))
