"""Calendar-night linear projection and symmetric box scores for MEarth."""
from me_data import *
DURS=np.array([.42,.62,.9,1.22,1.65,2.25,3.10,4.15])
BIN=360.
def basis(l):
    t,y,e=l.t,l.y,l.e
    # Local noon cut is within an hour or two of 18 UTC in either hemisphere.
    dates=np.floor(t-.25).astype(int);night,first,inv,counts=np.unique(dates,return_index=True,return_inverse=True,return_counts=True)
    u=night[inv];w=1./e**2
    S=lambda arr:np.bincount(inv,weights=arr)
    W=S(w);mx=S(w*t)/W;my=S(w*y)/W
    x=(t-mx[inv])*24.;z=y-my[inv]
    slope_var=S(w*x*x)+1./2200.**2
    beta=S(w*x*y)/slope_var
    z-=x*beta[inv]
    cumsum=lambda v:np.r_[0.,np.cumsum(v)]
    return SimpleNamespace(t=t,y=y,e=e,night=night,first=first,ix=inv,N=counts,W=W,slope=slope_var,aw=cumsum(w),ax=cumsum(x*w),ay=cumsum(z*w),origin=l.origin)
def centers(b):
    i=np.flatnonzero((b.N>=5)&(b.t[b.first+b.N-1]-b.t[b.first]>.020))
    if not len(i):return np.array([],int)
    lo=np.floor((b.t[b.first[i]]-b.origin)*BIN).astype(int)
    hi=np.ceil((b.t[b.first[i]+b.N[i]-1]-b.origin)*BIN).astype(int)
    return np.concatenate([np.arange(a,h+1)for a,h in zip(lo,hi)])
def values(b,tm,h):
    tm=np.asarray(tm);h=np.asarray(h);dt=h/48.
    i=np.searchsorted(b.t,tm-dt);j=np.searchsorted(b.t,tm+dt)
    n=j-i;u=b.ix[i.clip(0,len(b.t)-1)]
    w=b.aw[j]-b.aw[i];x=b.ax[j]-b.ax[i];prod=b.ay[j]-b.ay[i]
    den=w-w*w/b.W[u]-x*x/b.slope[u]
    good=(n>=1)&(b.N[u]-n>=2)&(den>.115*w)&(b.N[u]>=5)&(b.ix[(j-1).clip(0,len(b.t)-1)]==u)
    depth=np.where(good,prod/np.maximum(den,1.e-16),0.)
    z=np.where(good,prod/np.sqrt(np.maximum(den,1.e-16)),0.)
    frac=np.divide(den,w,out=np.zeros_like(den),where=w>0.)
    return SimpleNamespace(good=good,n=n,u=u,w=w,x=x,den=den,prod=prod,dep=depth,z=z,info=frac)
def maps(b,h,cc=None):
    if cc is None:cc=centers(b)
    tm=b.origin+cc/BIN;v=values(b,tm,h)
    use=v.good;anchor=use&(v.n>=2)
    scl=max(1.,mad(v.z[anchor])if anchor.sum()>10 else 1.)
    # Truncate individual night estimates for the scan only. The unconstrained
    # estimates are kept for sign-symmetric diagnostics and direct timing tests.
    i=np.flatnonzero(use);z=v.z[i]/scl
    power=np.sqrt(v.den[i])/scl
    return SimpleNamespace(cc=cc[i],t=tm[i],u=v.u[i],z=z,w=power,n=v.n[i],frac=v.info[i],scl=scl,h=h)
def guided(b,t0,p,h):
    v=values(b,b.origin+centers(b)/BIN,h);g=v.good&(v.n>=2)
    scl=max(1.,mad(v.z[g])if g.sum()>10 else 1.)
    nn=np.unique(np.rint((b.t-t0)/p).astype(int));tt=t0+nn*p
    r=values(b,tt,h);valid=r.good
    den=r.den[valid].sum();prod=r.prod[valid].sum()
    out=dict(n=int(valid.sum()),n_2=int(sum(r.n[valid]>=2)),strong=int(sum((r.z[valid]/scl)>=3.)),reverse=int(sum((r.z[valid]/scl)<=-3.)),scale=scl,in_bins=int(sum(r.n[valid])),depth=prod/den if den else 0.,err=scl/np.sqrt(den)if den else 0.,z=prod/np.sqrt(den)/scl if den else 0.)
    return out
def diagnostics():
    a,st,links,known=roster();rows=[]
    for tm in a['control_ids']:
        if not cached(tm):raise RuntimeError(tm)
        data=get_raw(tm)
        for trig in (False,True):
            for method in ['catalog','independent']:
                z=bundle(tm,method,trig,data);l=light(z);b=basis(l)
                for item in known[tm]:
                    p,t0,h=[float(item[x])for x in ('pl_orbper','pl_tranmid','pl_trandur')]
                    o=guided(b,t0,p,h);q=guided(b,t0+p/2.,p,h)
                    rows.append(dict(tm=tm,planet=item['pl_name'],triggered=int(trig),method=method,nraw=len(z),nbins=len(l.t),half_z=q['z'],**o))
                    print(item['pl_name'],trig,method,'n',len(z),'events',o['n'],o['strong'],o['reverse'],'ppm',round(o['depth']),round(o['err']),'z',round(o['z'],2),'half',round(q['z'],2),flush=True)
    write('derived/controls.csv',rows)
if __name__=='__main__':diagnostics()
