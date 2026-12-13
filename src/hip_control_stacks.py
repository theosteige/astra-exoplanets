"""Detector-time tests using the fixed four-passage ephemeris.
Same spacecraft cadence numbers and quality gates for target and comparison
light curves. Applicable to the candidate, not an unbiased survey FAP.
"""
from hip_control_more import *
from scipy.stats import norm
from numpy.linalg import lstsq
def readone(sec,tic,fast):
    if tic==HIP:return fast_lc(sec) if fast else native(sec)
    p=cpath(tic,sec) if fast else IN/'controls'/str(sec)/f'{tic}.npz'
    with np.load(p) as d:return {k:d[k] for k in ['CADENCENO','QUALITY','SAP_FLUX','PDCSAP_FLUX','SAP_BKG']}
@lru_cache(None)
def baseline():
    a=pd.read_csv(OUT/'chains/hybrid_gp_high_params.csv').set_index('par')['median']
    return a.t0,a.p,a.k,a.impact,a.dur,a.u,a.v
def cadence(sec,fast,field,pol='clean',span=.62):
    a=readone(sec,HIP,fast)
    e,p,k,b,d,u,v=baseline()
    t=a['TIME'];q=a['QUALITY']
    mid=e+round((MID[sec]-e)/p)*p
    mask=(abs(t-mid)<span)&~others(t)&valid(q,sec,pol)&np.isfinite(a[field])&(a[field]>0.)
    sel=np.flatnonzero(mask)
    groups=np.cumsum(np.r_[0,np.diff(t[sel])>.25])
    x=t[sel]-mid
    sel=sel[np.isin(groups,np.unique(groups[abs(x)<.14]))]
    x=t[sel]-mid
    g=-transit(x,p,k,b,d,u,v,n=1 if fast else 5,exp=1./(4320 if fast else 720))/(k*k*1e6)
    return a['CADENCENO'][sel],x,g
def estimate(x,h,y,degree=1):
    X=np.column_stack([x**j for j in range(degree+1)])
    return compare(x,h,y,X)
def one(sec,tic,fast,field,pol,inputs):
    cad,x,h=inputs
    d=readone(sec,tic,fast)
    i=np.searchsorted(d['CADENCENO'],cad)
    if len(d['CADENCENO'])==0:return None
    i=np.clip(i,0,len(d['CADENCENO'])-1)
    flux=d[field][i].astype(float)
    ok=(d['CADENCENO'][i]==cad)&valid(d['QUALITY'][i],sec,pol)&np.isfinite(flux)&(flux>0)
    if ok.mean()<.64 or ok[h>.5].mean()<.50 or ok[abs(x)>.165].mean()<.50:return None
    base=np.median(flux[ok&(abs(x)>.165)])
    y=(flux/base-1.)*1e6
    noise=mad(np.diff(y[ok]))/np.sqrt(2.)
    if noise<30:return None
    X=np.c_[np.ones(len(x)),x]
    z=y-X@np.linalg.lstsq(X[ok],y[ok],rcond=None)[0]
    ok&=(abs(z-np.median(z[ok]))<8.*max(noise,mad(z[ok])))
    if ok.mean()<.64 or ok[h>.5].mean()<.50:return None
    dep,w,err,sc=estimate(x[ok],h[ok],y[ok])
    qdep,qw,qerr,qsc=estimate(x[ok],h[ok],y[ok],2)
    m=ok&(abs(x)>.165)
    if m.sum()<32:return None
    z=y-X@lstsq(X[m],y[m],rcond=None)[0]
    red=mad(z[m])/sc
    res=z.copy();res[~ok]=np.nan
    summary=dict(sec=sec,field=field,policy=pol,fast=fast,tic=tic,n=ok.sum(),ng=(ok&(h>.5)).sum(),fraction=ok.mean(),
                 dep=dep,w=w,err=err,z=dep/err,qdep=qdep,qerr=qerr,qz=qdep/qerr,red=red,noise=sc)
    return summary,res
def case(sec,typ,method,span=.62):
    fast=typ=='fast'
    stars=pd.read_csv(COUT/(typ+'.csv'))
    stars=stars[stars.sector==sec]
    if len(stars)==0:return
    field='SAP_FLUX' if method=='sap' or (sec==97 and not fast) else 'PDCSAP_FLUX'
    pol='scattered' if sec==97 and not fast else 'clean'
    ref=cadence(sec,fast,field,pol,span);cad,x,h=ref
    assert len(x)>130
    meta=stars.set_index('tic')
    records=[];arr=[]
    for tic in [HIP]+meta.index.to_list():
        v=one(sec,tic,fast,field,pol,ref)
        if v is None:continue
        row,z=v
        row.update(method=method,test=typ,span=span)
        if tic==HIP:row.update(sep=0.,match=True,tmag=header(sec)['TESSMAG'])
        else:row.update(meta.loc[tic,['sep','match','tmag']].to_dict())
        records.append(row);arr.append(z)
    s=pd.DataFrame(records)
    assert s.tic.iloc[0]==HIP
    A=np.stack(arr)
    q=s.iloc[0]
    use=(s.tic!=HIP)&(s.red<3.)&(s.fraction>.82)
    oot=(abs(x)>.165)
    def synth(ix,zlabel):
        if ix.sum()<3:return None
        r=A[ix]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            m=np.nanmedian(r,axis=0)
        ok=np.isfinite(m+A[0])
        k,e,err,sc=estimate(x[ok],h[ok],m[ok])
        b,t,bst,_=estimate(x[ok],h[ok],(A[0]-m)[ok])
        # Estimate the differential response also allowing a free common-mode gain.
        mat=np.c_[np.ones(ok.sum()),x[ok],m[ok]]
        db,_,ee,_=compare(x[ok],h[ok],A[0,ok],mat)
        return dict(group=zlabel,method=method,sec=sec,test=typ,field=field,span=span,n=ix.sum(),above=int((s.z[ix]>=q.z).sum()),
                    maxz=s.z[ix].max(),minz=s.z[ix].min(),target=q.dep,err=q.err,z=q.z,median_depth=k,median_err=err,
                    difference=b,differr=bst,diffz=b/bst,free=db,free_err=ee,free_z=db/ee)
    totals=[]
    for ix,tag in [(use,'selected'),(use&s.match,'detector'),(use&abs(s.tmag-9.45).lt(1.2),'magnitude'),(s.tic!=HIP,'all')]:
        v=synth(ix,tag)
        if v:totals.append(v)
    return s,pd.DataFrame(totals)
def condense(t,dep,err):
    rows=[]
    for k,g in t.groupby('tic'):
        if len(g)!=4:continue
        d=g[dep].values;e=g[err].values
        sig=1./np.linalg.norm(1./e);depth=sig**2*(d/e**2).sum()
        z=d/e
        rows.append(dict(tic=k,est=dep,tmag=g.tmag.median(),sep=g.sep.max(),match=g.match.sum(),red=g.red.max(),depth=depth,sig=sig,
                         z=depth/sig,minz=z.min(),z2=(z>2.).sum(),chisq=np.sum(((d-depth)/e)**2),
                         pull730=np.sum(((d-730.)/e)**2),qmin=np.min(g.fraction)))
    return pd.DataFrame(rows)
def run(tags):
    stats=[];rows=[];sets=[]
    for typ in tags:
        for method in ['preferred','sap']:
            for sec in SEC4:
                if typ=='fast' and sec==30:continue
                for span in [.62,.87]:
                    s,d=case(sec,typ,method,span)
                    stats.append(s);rows.append(d)
    t=pd.concat(stats,ignore_index=True)
    s=pd.concat(rows,ignore_index=True)
    t.to_parquet(COUT/'scores.parquet',index=False)
    s.to_csv(COUT/'common.csv',index=False)
    print(s[(s.group=='selected')&(s.span==.62)&(s.method=='preferred')][['sec','test','field','n','above','maxz','target','err','z','median_depth','median_err','difference','differr','free_z']].round(2).to_string(index=False),flush=True)
    for (method,span),q in t[t.test=='all4'].groupby(['method','span']):
        for dep,err in [('dep','err'),('qdep','qerr')]:
            a=condense(q,dep,err)
            a['method']=method;a['span']=span;sets.append(a)
            m=a.tic==HIP
            print(method,span,dep,'n',len(a)-1,'z',round(a.z[m].iloc[0],2),'other range',np.round([a.z[~m].min(),a.z[~m].max()],2),'all 4 minz',round(a.minz[m].iloc[0],2),round(a.minz[~m].max(),2),'n>2(all)',np.sum((a.z2==4)&~m),flush=True)
    if sets:pd.concat(sets,ignore_index=True).to_csv(COUT/'stack.csv',index=False)
if __name__=='__main__':run(sys.argv[1:] or ['fast','all4'])

