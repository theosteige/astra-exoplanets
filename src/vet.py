"""Transit-wise ranking and consistency tests. Scores are descriptive, not calibrated FAPs."""
from prepare import *
from types import SimpleNamespace
class Window:
    def __init__(self,t,y,w,sec):
        self.t=t;self.y=y;self.w=w;self.sec=sec
        self.cw=np.r_[0.,np.cumsum(w)]
        self.cs=np.r_[0.,np.cumsum(-y*w)]
        a=np.flatnonzero(np.diff(t)>.42)
        self.lo=t[np.r_[0,a+1]]
        self.hi=t[np.r_[a,len(t)-1]]
    def events(self,p,e,d,sign=1):
        # Generate cycles only across observing intervals, allowing gap crossings.
        a=np.ceil((self.lo-e-d*.5)/p).astype('i8')
        b=np.floor((self.hi-e+d*.5)/p).astype('i8')
        l=np.maximum(0,b-a+1);off=l.cumsum()-l
        k=(a-off).repeat(l)+np.arange(l.sum())
        if len(k)>1 and (np.diff(k)==0).any():k=np.unique(k)
        mid=e+k*p
        span=min(2.2*d,.485*p)
        gap=min(.78*d,.59*span)
        i0,i1,i2,i3,i4,i5=np.searchsorted(self.t,mid[None,:]+np.array([-span,-gap,-.5*d,.5*d,gap,span])[:,None])
        a=self.cw[i3]-self.cw[i2];b=self.cw[i1]-self.cw[i0];c=self.cw[i5]-self.cw[i4]
        u=(self.cs[i3]-self.cs[i2])*sign;v=(self.cs[i1]-self.cs[i0])*sign;l=(self.cs[i5]-self.cs[i4])*sign
        pos=i2<len(self.t)
        sec=self.sec[np.minimum(i2,len(self.t)-1)]
        return dict(k=k,mid=mid,sec=sec,w=a,sum=u,lw=b,ls=v,rw=c,rs=l,n=i3-i2)
    def assess(self,p,e,d,sign=1):
        data=self.events(p,e,d,sign)
        return assess(data)
def estimate(u,w):
    a=w.sum()
    if a<=0:return np.nan,0.,np.inf
    return u.sum()/a,u.sum()/np.sqrt(a),1./np.sqrt(a)
def assess(data):
    k,mid,sec,a,u,b,v,c,l,n=(data[x] for x in ['k','mid','sec','w','sum','lw','ls','rw','rs','n'])
    m=(a>0)
    if not np.any(m):return dict(nevt=0,nlocal=0,z=0,local=0)
    dep,snr,err=estimate(u,a)
    re=snr**2
    iv=np.argmax(2*u*dep-a*dep**2)
    best=(2*u[iv]*dep-a[iv]*dep**2)
    notbest=(u.sum()-u[iv])/np.sqrt(max(1,a.sum()-a[iv])) if m.sum()>1 else 0.
    ev1=(k%2==0)&m;ev2=m&~ev1
    x1,z1,e1=estimate(u[ev1],a[ev1]);x2,z2,e2=estimate(u[ev2],a[ev2])
    diff=(x1-x2)/np.sqrt(e1**2+e2**2) if min(ev1.sum(),ev2.sum())>0 else np.nan
    zs=u[m]/np.sqrt(a[m])
    res=zs-dep*np.sqrt(a[m]);chisq=(res**2).sum()/max(1,len(res)-1)
    _,j=np.unique(sec[m],return_inverse=True)
    bysec=np.bincount(j,weights=u[m])
    wsec=np.bincount(j,weights=a[m])
    snrsec=bysec/np.sqrt(wsec)
    imax=np.argmax(2*bysec*dep-wsec*dep**2)
    nosec=(bysec.sum()-bysec[imax])/np.sqrt(max(1,wsec.sum()-wsec[imax])) if len(bysec)>1 else 0.
    r=(a>0)&(b>.16*a)&(c>.16*a)
    aa=a[r];bb=b[r];cc=c[r]
    lw=1./(1/aa+.25/bb+.25/cc)
    ls=(u[r]/aa-.5*(v[r]/bb+l[r]/cc))*lw
    ld,loc,le=estimate(ls,lw)
    zl=ls/np.sqrt(lw)
    red=(np.sum((zl-ld*np.sqrt(lw))**2)/max(1,len(zl)-1))**.5 if len(zl) else 0.
    return dict(nevt=m.sum(),nlocal=r.sum(),nsec_evt=len(bysec),z=snr,ppm=dep*1.e6,sigppm=err*1.e6,even=z1,odd=z2,diff=diff,nomax=notbest,nosec=nosec,chi=chisq,red=red,zm=zs.max(),neg=zs.min(),n2=(zs>2).sum(),n3=(zs>3).sum(),nsec2=(snrsec>2).sum(),smin=snrsec.min(),smax=snrsec.max(),bp=best/max(.001,re),local=loc,lppm=ld*1.e6,lsig=le*1.e6,ln2=(zl>2).sum(),ln3=(zl>3).sum(),peak=mid[iv])
def loadwin(tic,sel=None):
    with np.load(ROOT/f'{tic}.npz') as h:
        t,y,w,sec=[h[k] for k in ['t','y','w','sec']]
        tau1=float(h['tau1'])
    if sel is not None:
        m=sel(sec)
        t,y,w,sec=t[m],y[m],w[m],sec[m]
    return Window(t,y,w,sec),tau1
@lru_cache(None)
def prior():
    a=pd.concat([pd.read_csv(R/'known.csv'),pd.read_csv(R/'external.csv')],ignore_index=True)
    return {k:g.pl_orbper.to_numpy() for k,g in a[a.pl_orbper>0].groupby('tic')}
def aliases(p,names):
    # Flag simple period ratios. A flag is a cue to check event timing.
    if not len(names):return np.zeros_like(p)
    r=p[:,None]/np.asarray(names)[None,:]
    opt=np.minimum(abs(r-1.),abs(1./r-1.))
    return np.min(opt,axis=1)
def metrics(path,outdir,tag):
    tic=int(path.stem)
    dest=outdir/path.name
    if dest.exists():return
    q=pd.read_csv(path)
    win,tau1=loadwin(tic,{'early':lambda s:s<75,'late':lambda s:s>=75}.get(tag))
    q['dr']=q.dur/(tau1*q.period**(1/3))
    q['known']=aliases(q.period.to_numpy(),prior().get(tic,[])) if tic in prior() else 100.
    q['opp']=np.where(q.sign>0,q[q.sign<0].snr.max(),q[q.sign>0].snr.max())
    q['floor']=q.groupby('sign')['snr'].transform('min')
    g=pd.DataFrame([win.assess(r.period,r.t0,r.dur,r.sign) for r in q.itertuples()])
    q=pd.concat([q,g],axis=1)
    q.to_csv(dest.with_suffix('.tmp'),index=False)
    dest.with_suffix('.tmp').replace(dest)
def run(tag='main'):
    d=R/'vet'/tag;d.mkdir(parents=True,exist_ok=True)
    a=sorted((R/'periods'/tag).glob('*.csv'))
    st=time.monotonic()
    prior()
    for i,f in enumerate(a):
        try:metrics(f,d,tag)
        except Exception:print('FAILED',f);traceback.print_exc()
        if i%40==0:print(i,len(a),round(time.monotonic()-st,2),flush=True)
    print('done',len(a))
def summary(tag='main'):
    t=pd.concat([pd.read_csv(f) for f in (R/'vet'/tag).glob('*.csv')],ignore_index=True)
    t['rating']=(t.z*.42+t.local*.40+t.nomax*.12+t.nosec*.06-.8*np.maximum(0,t.red-1.4)-1.5*np.maximum(0,t.bp-.3)-.42*np.maximum(0,t.opp-6.8)-.7*np.maximum(0,t.floor-6.2)-1.0*np.maximum(0,abs(t['diff'])-2.5).fillna(0))
    t.to_parquet(R/(tag+'_metrics.parquet'),index=False)
    return t
if __name__=='__main__':
    tag=sys.argv[1] if len(sys.argv)>1 else 'main'
    run(tag);t=summary(tag)
    print(len(t),t.tic.nunique())
