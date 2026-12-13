"""Spectral window, stability and line diagnostics for Doppler peaks.

These are overlapping subsets of the discovery spectra. They can show
where a peak comes from, not deliver independent replications.
"""
from rv_lock import *
from scipy.linalg import qr
from scipy.special import stdtr
import itertools,sys
CO=ROOT/'consistency';CO.mkdir(exist_ok=True)
def enter(t,priority=1,p=None):
    x=pd.read_csv(LOCK/'peaks.csv')
    x=x[x.tic==t].copy()
    if p is not None:return x.iloc[np.argmin(abs(x.p0-p))]
    return x[x.priority==priority].iloc[0]
def regions(d):
    o=d.sort_values('t')
    x=np.arange(len(o))
    yield 'all',o
    for n,k in [(2,'half'),(3,'third')]:
        if len(o)<n*14:continue
        for i,j in enumerate(np.array_split(x,n)):yield k+str(i+1),o.iloc[j]
    for name,h in o.groupby('ins'):
        if len(h)>=12 and len(h)<len(o):yield name,h
    # Divide observing seasons using the largest gap in annual coverage.
    phase=o.t.values%365.256;cut=np.sort(phase)
    div=cut[np.argmax(np.diff(np.r_[cut,365.256+cut[0]]))]
    yr=np.floor((o.t.values-div-1.e-6)/365.256).astype(int)
    for i in np.unique(yr):
        idx=yr==i
        if sum(idx)<6:continue
        if sum(idx)>=12:yield 'season'+str(i),o[idx]
        yield 'drop'+str(i),o[~idx]
def features(d):
    a=['berv','bis','fwhm','contrast','shk']
    if 'CRX'in d:a=['BERV','CRX','dLW','Halpha','NaD1','NaD2','RHKp','NZPmlc','ExpTime']
    return a
def aux(d,col):
    h=d[d[col].notna()].copy()
    h=h[h.groupby('ins').t.transform('size')>=4]
    if len(h)<16:return
    y=h[col].to_numpy();s=mad(y)
    if not s>0:return
    h['err']=.2
    h['v']=np.clip((y-np.median(y))/s,-6.,6.)
    return h
def check_signal(r):
    t=int(r.tic);ref=r.t0;p=r.p0
    rows=[];win=[]
    for name in ['original','mlc','drs']:
        if t not in reductions(name):continue
        d=reductions(name)[t]
        for part,h in regions(d):
            if len(h)<12:continue
            for mode in ['trend','act']:
                act=mode=='act'
                try:b=Star(t,h,order=2 if act else 1,prior=2 if act else 1,activity=act)
                except ValueError:continue
                rec=b.betas(np.array([p]),np.array([ref])).iloc[0]
                angles=2.*np.pi*(b.t-ref)/p
                m=-np.sin(angles)
                pred=projected(b.Q,b.sw*m*r.K0);rss=(b.r-pred)@(b.r-pred)
                rows.append(dict(tic=t,priority=r.priority,name=r['name'],p=p,reduction=name,region=part,mode=mode,n=len(h),dof=b.dof,span=np.ptp(b.t),
                          start=b.t.min(),end=b.t.max(),ll=rec.ll,proj=rec.K,se=rec.Kerr,amp=rec.freeK,angle=rec.angle,sin=rec.ks,cos=rec.kc,
                          esin=rec.ks_err,ecos=rec.kc_err,fixed=.5*b.dof*np.log(b.rss/rss),jitter=b.jit))
        for col in features(d) if name!='drs'else []:
            h=aux(d,col)
            if h is None:continue
            b=Star(t,h,order=1,prior=0)
            fields=np.r_[p,2*p,p/2,3*p,4*p]
            rec=b.betas(fields,np.full(len(fields),ref))
            ps=np.linspace(1./min(4000.,np.ptp(b.t)),1./.9,int(6.*np.ptp(b.t)))
            spec=b.betas(1./ps)
            for band,lo,hi in [('full',.95,3000.),('spin',4.,100.),('near',p*.9,p*1.1)]:
                z=spec[spec.p.between(lo,hi)]
                if not len(z):continue
                best=z.loc[z.ll.idxmax()]
                win.append(dict(tic=t,priority=r.priority,name=r['name'],p=p,reduction=name,field=col,n=len(h),band=band,
                                ll=rec.ll.iloc[0],ll2=rec.ll.iloc[1],half=rec.ll.iloc[2],ll3=rec.ll.iloc[3],ll4=rec.ll.iloc[4],
                                offset=rec.angle.iloc[0],top=best.p,strength=best.ll))
    df=pd.DataFrame(rows);diag=pd.DataFrame(win)
    prefix=CO/f'{t}_{int(r.priority)}'
    df.to_csv(str(prefix)+'_windows.csv',index=False)
    diag.to_csv(str(prefix)+'_indicators.csv',index=False)
    return df,diag
def walk(keys):
    check()
    for val in keys:
        s=val.split(':');r=enter(int(s[0]),int(s[1])if len(s)>1 else 1)
        a,b=check_signal(r)
        m=a[(a['mode']=='trend')&(a.reduction=='mlc')]
        if not len(m):continue
        print('stability',r.tic,r['name'],round(r.p0,5),round(r.K0,2),'all halves (K, err, phase, log)',flush=True)
        print(m[m.region.isin(['all','half1','half2'])][['proj','se','angle','fixed']].round(2).values.tolist(),flush=True)
        dr=m[m.region.str.startswith('drop')]
        if len(dr):
            y=dr.loc[dr.fixed.idxmin()]
            print('weakest',y.region,round(y.fixed,1),round(y.proj,1),'top proxy',b.loc[b.ll.idxmax(),'field'],round(b.ll.max(),1),flush=True)
if __name__=='__main__':walk(sys.argv[1:])

