"""Allowed periods for the TOI-2482 transit signal. Project extra events
over all four two-minute and both full-frame series. Do not regard timing
revisions as independent recoveries or interpret a gap as no eclipse.
"""
from tic117_fit import *
from tic197_aux import odds
from scipy.stats import norm
def shape(w,m,c=0.):
    return -transit(w.x-c,m.period,m.k,m.b,m.days,m.u,m.v,w.dt,n=min(43,max(5,int(round(1440.*w.dt))|1)))
def checks(m,mode='main',maxn=147):
    events=[];rows=[];long=[]
    for s in SECS:
        prod='sap' if (mode=='sap' or (mode=='main' and s<90)) else 'pdc'
        v=lc(T,s,prod)
        for n in range(0,maxn+1):
            p=m.period/n if n else Pold
            e=m.epoch if n else T0
            d=m.days if n else 4.729/24.
            dep=m.depth if n else 590.
            for i in cycles(v,p,e,d):
                tc=e+p*i
                oc=i/n if n else np.nan
                ref=(s in OBS and i==n*OBS[s]) if n else s<90
                val=v.ok&(abs(v.t-tc)<d*.5)
                other=v.valid&(abs(v.t-tc)<d*.5)
                pred=dict(tic=T,s=s,prod=prod,mode=mode,n=n,p=p,i=i,cy=oc,tc=tc,ref=ref,
                    nclean=val.sum(),bad=(other&~val).sum(),frac=val.sum()*v.dt/d,dep=dep,dur=d*24)
                # The S98 gap coincides with a major downlink. Do not
                # fit a baseline across the 0.2 d discontinuity.
                if (ref or n<3 or (not n)) or (not ref and val.sum()>=4):
                    w=vis(v,T,tc,d,i,fac=0.,binwin=4,width=min(3.,p*.46/d))
                else:w=None
                if w is None:
                    events.append(pred);continue
                mod=shape(w,m) if n else signal(w)*dep
                q=odds(w.t,w.y,w.err,mod)
                pred.update(gain=q,cov=(mod@mod)*w.dt/(d*dep**2),nleft=w.left,nright=w.right)
                if n<8 and ((not ref) or n<=1):
                    z=evaluate(w,dep,model=mod/dep)
                    pred.update({k:z[k] for k in ['depth','lo','hi','sc','red_rms','white']})
                    if n<=1:
                        shifts=np.linspace(-.10,.10,97)
                        for dx in shifts:
                            g=shape(w,m,dx) if n else signal(w,dx)*dep
                            long.append(dict(tic=T,s=s,i=i,n=n,mode=mode,tc=tc,dx=dx,gain=odds(w.t,w.y,w.err,g)))
                events.append(pred)
    x=pd.DataFrame(events)
    for n,g in x.groupby('n'):
        out=g[~g.ref]
        rows.append(dict(mode=mode,n=n,p=g.p.iloc[0],nexp=len(out),seen=out.gain.notna().sum(),full=sum(out.frac>.8),
                 at_ref=g[g.ref].gain.sum(),other=out.gain.sum(),best=out.gain.max(),worst=out.gain.min(),
                 sectors=' '.join(str(int(s))for s in sorted(out[out.gain.notna()].s.unique()))))
    return x,pd.DataFrame(rows),pd.DataFrame(long)
def run():
    v=samples();m=SimpleNamespace(**v.median().to_dict())
    y=[];z=[];w=[]
    for mode,mx in [('main',147),('sap',7),('qlp',7)]:
        a,b,c=checks(m,mode,mx)
        y.append(a);z.append(b);w.append(c)
        print(b.head(8).round(3).to_string(index=False),flush=True)
    y=pd.concat(y,ignore_index=True);z=pd.concat(z,ignore_index=True);w=pd.concat(w,ignore_index=True)
    z.to_csv(HOME/'aliases.csv',index=False)
    y.to_csv(HOME/'events.csv',index=False)
    w.to_csv(HOME/'shifts.csv',index=False)
    from scipy.special import logsumexp
    for mode in w['mode'].unique():
        g=w[(w.n==0)&(w.s>90)&(w['mode']==mode)]
        # Simulate the catalogue period and epoch errors. The quoted
        # covariance is unavailable. Entries well outside windows are
        # treated conservatively as neutral under either hypothesis.
        for rho in [0.,-.95,.95]:
            rng=np.random.default_rng(1080504)
            u,v=rng.normal(size=(2,32768));a=np.zeros(len(u))
            for i,d in g.groupby('i'):
                dx=.0064142*u+.0002251*i*(rho*u+np.sqrt(1.-rho**2)*v)
                a+=np.interp(dx,d.dx,d.gain,left=0.,right=0.)
            print('catalogue forecast',mode,rho,np.round(np.quantile(a,[.025,.5,.975]),3),round(logsumexp(a)-np.log(len(a)),2),flush=True)
def summary():
    cols='epoch period hours depth ingress k b rho'.split()
    df=[]
    for f in sorted(HOME.glob('fit_*.parquet')):
        a=pd.read_parquet(f);name=f.stem.split('_')[1]
        df.append(a.assign(name=name))
    d=pd.concat(df)
    rr=[]
    for name,a in d.groupby('name'):
        for key in cols:
            l0,l,m,h,h0=a[key].quantile([.025,.16,.50,.84,.975])
            rr.append(dict(name=name,n=a.ensemble.nunique(),key=key,median=m,lo=m-l,hi=h-m,l95=l0,h95=h0))
    z=pd.DataFrame(rr);z.to_csv(HOME/'fit.csv',index=False)
    print(z.query('name=="main"').round(7).to_string(index=False))
if __name__=='__main__':
    summary()
    if 'quick'not in sys.argv:run()
