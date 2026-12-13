"""Fixed-template clocks under whole-sector Gaussian noise.
Fit the two previously reported transit depths simultaneously, at each
sector. Do not protect the proposed transit when fitting the GP. Compute
a phase scan on the actual irregular timestamps with fully correlated
normalization in each sector. Give every phase, including those with little
coverage. Geometry and timing are estimates learned from TESS.
"""
from tic425_activity import *
import time
PH=HOME/'phase';PH.mkdir(exist_ok=True)
def model(d,m,phase=0.,factor=1.,shift=0.):
    x=delta(d.t,m.period*factor,m.epoch+phase*m.period+shift)
    return template(m,x,d.dt)
def normalize(s,src='pdc',kind='rot',nb=6,how='free',protect=False):
    d=series(s,src,nb)
    pars=fit(s,src,kind,protect,nb)
    gp,_,_=likelihood(pars['theta'],d,kind,False,True)
    X=d.X.copy();y=d.y.copy()
    for b in models()[1:]:
        g=model(d,b)
        if not np.any(g>.1):continue
        if how=='free':X=np.c_[X,g]
        if how=='visits':
            c=np.rint((d.t-b.epoch)/b.period)
            for j in np.unique(c[g>.2]):X=np.c_[X,g*(c==j)]
    U=gp.apply_inverse(X)
    V=np.linalg.inv(U.T@X)
    def apply(v):
        return gp.apply_inverse(v)-U@(V@(U.T@v))
    return SimpleNamespace(d=d,m=body(0),gp=gp,X=X,U=U,V=V,apply=apply,y=y,py=apply(y),s=s)
def stats(num,den,ref):
    ok=den>1.e-10
    safe=np.where(ok,den,np.inf)
    return dict(num=num,den=den,depth=num/safe,se=np.where(ok,safe**-.5,np.inf),z=num/np.sqrt(safe),gain=num*ref-.5*den*ref**2)
def qr(u,g):
    den=g@u.apply(g)
    return stats(-g@u.py,den,u.m.depth)
def summary(u):
    y=u.y;d=u.d;m=u.m
    g=model(d,m)
    return qr(u,g)
def phases(u,nphase=4096,chunk=128):
    d=u.d;m=u.m;f=np.arange(-nphase//2,nphase//2)/nphase
    y=u.py
    obs=[];exact=[]
    # Evaluate all periodic trains, preserving cross terms at separate visits.
    # Work in small batches so no n x n inverse covariance is needed.
    times=delta(d.t,m.period,m.epoch)
    z=model(d,m);alt=u.apply(z)*m.depth+y
    for start in range(0,len(f),chunk):
        l=f[start:start+chunk]
        dx=delta(times[:,None],m.period,l[None,:]*m.period)
        g=template(m,dx,d.dt)
        use=(g>.10).sum(0)
        C=u.apply(g);den=np.einsum('ij,ij->j',g,C)
        q=stats(-y@g,den,m.depth)
        q2=stats(-alt@g,den,m.depth)
        obs.append(pd.DataFrame(dict(phase=l,days=l*m.period,s=u.s,npt=use,eff=g.sum(0)*d.dt/m.days,
                  **q,after=q2['num'],after_z=q2['z'],after_gain=q2['gain'])))
    out=pd.concat(obs,ignore_index=True)
    np.testing.assert_allclose(summary(u)['z'],out.z.iloc[len(f)//2],atol=2.e-7,rtol=1.e-6)
    return out
def combine(df,col='num',ref=None):
    if ref is None:ref=body(0).depth
    z=df.groupby('phase').agg(num=(col,'sum'),den=('den','sum'),npt=('npt','sum'),eff=('eff','sum'),days=('days','first')).reset_index()
    for k,r in stats(z.num.to_numpy(),z.den.to_numpy(),ref).items():z[k]=r
    return z
def position(a,col,sel,ref):
    d=a.loc[sel,col]
    if len(d)==0:return {}
    i=d.idxmax();p=a.loc[i]
    return dict(maximum=d.max(),atphase=p.phase,n=len(d),equiv=(d>=ref).sum(),minval=d.min(),sd=d.std(),q99=d.quantile(.99))
def check(kind='rot',nb=6,nphase=4096,how='free'):
    rec=[]
    for src in ['pdc','sap']:
        dfs=[];begin=time.monotonic()
        for s in SALL:
            code=PH/f'{src}_{s}_{kind}_{how}_{nb}_{nphase}.parquet'
            if code.exists():r=pd.read_parquet(code)
            else:
                u=normalize(s,src,kind,nb,how)
                r=phases(u,nphase)
                r.to_parquet(code.with_suffix('.tmp'),index=False);code.with_suffix('.tmp').replace(code)
            dfs.append(r)
            print(src,kind,how,s,round(time.monotonic()-begin,2),flush=True)
        df=pd.concat(dfs,ignore_index=True)
        selections={'all':SALL,'earlier':[13],'train':SECS,'omit94':[13,27,67,92],'cleantrain':[27,67,92]}
        for tag,secs in selections.items():
            for col in ['num','after']:
                a=combine(df[df.s.isin(secs)],col)
                central=a[a.phase==0.].iloc[0]
                half=a[a.phase==-.5].iloc[0]
                # Skip +/- 1.5 durations of the original transit. Report blanks too.
                valid=(abs(a.days)>1.5*body(0).days)&(a.den>.50*central.den)
                for sign in [1,-1]:
                    b=a.copy();b['z']*=sign
                    st=position(b,'z',valid,central.z)
                    row=dict(src=src,kind=kind,how=how,nb=nb,nphase=nphase,tag=tag,col=col,sign=sign,depth=central.depth,
                        err=central.se,z=central.z,delta=central.gain,anti_d=half.depth,anti_s=half.se,anti_z=half.z,
                        anti_gain=half.gain,**st)
                    rec.append(row)
    a=pd.DataFrame(rec);a.to_csv(PH/f'scores_{kind}_{how}_{nb}_{nphase}.csv',index=False)
    print(a.query('col=="num" and sign==1')[['src','tag','depth','err','z','anti_d','anti_s','maximum','minval','n','equiv','sd']].round(3).to_string(index=False),flush=True)
def fixedtests(src,kind='rot',how='free',nb=6):
    seq=[normalize(s,src,kind,nb,how)for s in SALL]
    m=body(0);L=[]
    trains=[]
    for u in seq:
        g=model(u.d,m);C=u.apply(g)
        tr=g@C
        c=np.rint((u.d.t-m.epoch)/m.period).astype(int)
        trains.append((g,C,tr,c))
    for rule in ['primary','odd','even','anti','quarter','otherquarter']+['sub'+str(n)for n in range(2,25)]:
        h=[]
        for u,(g,C,tr,c)in zip(seq,trains):
            if rule in ['odd','even']:
                r=g*(c%2==(1 if rule=='odd'else 0))
            elif rule=='primary':r=g
            elif rule in ['anti','quarter','otherquarter']:r=model(u.d,m,phase=dict(anti=.5,quarter=.25,otherquarter=-.25)[rule])
            else:
                n=int(rule[3:])
                r=model(u.d,m,factor=1./n)-g
            # Remove the modeled primary everywhere else. For small period
            # divisors some templates partially overlap, handled explicitly.
            yy=u.py
            if rule in ['odd','even']:yy=u.py+u.apply(g-r)*m.depth
            elif rule!='primary':yy=u.py+C*m.depth
            z=stats(-yy@r,r@u.apply(r),m.depth)
            h.append(dict(s=u.s,**z))
        a=pd.DataFrame(h)
        for tag,units in [('all',SALL),('spoc',SECS),('old',[13]),('drop94',[13,27,67,92])]:
            b=a[a.s.isin(units)]
            st=stats(b.num.sum(),b.den.sum(),m.depth)
            L.append(dict(source=src,kind=kind,how=how,rule=rule,sample=tag,**st))
    return L
def fixed_set():
    rows=[]
    for src in ['pdc','sap']:
        for kind in ['sho','rot','mat']:
            for how in ['free','sub','visits']:rows+=fixedtests(src,kind,how)
    d=pd.DataFrame(rows);d.to_csv(PH/'aliases.csv',index=False)
    print(d.query('source=="pdc" and how=="free" and kind=="rot" and sample=="all"')[['rule','depth','se','z','gain']].head(9).round(3).to_string(index=False),flush=True)
def times(src='pdc',kind='rot',nb=6,how='free'):
    dt=np.arange(-210.,211.,1.)
    buf=[];summ=[]
    for s in SALL:
        u=normalize(s,src,kind,nb,how);d=u.d;m=u.m
        g=model(d,m)
        for k,cy,tc in events(s):
            if k:continue
            t=d.t-tc
            mt=g*(abs(t)<m.days)
            effective=u.py+m.depth*u.apply(g-mt)
            sel=abs(t)<.32
            G=np.zeros((len(t),len(dt)))
            G[sel]=template(m,t[sel,None]-dt[None,:]/1440.,d.dt)
            P=u.apply(G)
            st=stats(-effective@G,np.einsum('ij,ij->j',P,G),m.depth)
            p=pd.DataFrame(dict(s=s,cy=cy,tc=tc,source=src,kind=kind,how=how,offset=dt,**st))
            buf.append(p)
            for width in (50.,150.):
                v=p[abs(p.offset)<=width]
                w=softmax(v.gain.to_numpy())
                lo,med,hi=np.interp([.15865,.5,.84135],w.cumsum()-.5*w,v.offset)
                z=v[v.offset==0].iloc[0]
                summ.append(dict(s=s,cy=cy,tc=tc,source=src,kind=kind,how=how,width=width,mid=med,lo=med-lo,hi=hi-med,
                    peak=v.offset.iloc[np.argmax(w)],peakln=v.gain.max(),at=z.gain,z=z.z,depth=z.depth,se=z.se,elpd=logsumexp(v.gain)-np.log(len(v))))
    v=pd.DataFrame(summ)
    v.to_csv(PH/f'times_{src}_{kind}_{how}_{nb}.csv',index=False)
    pd.concat(buf,ignore_index=True).to_parquet(PH/f'tcurve_{src}_{kind}_{how}_{nb}.parquet',index=False)
    print(src,kind,how,v.query('width==50')[['s','cy','mid','lo','hi','peak','at','z','depth','se']].round(2).to_string(index=False))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='aliases':fixed_set()
        elif arg=='times':
            for src in ['pdc','sap']:
                for kind in ['rot','sho']:
                    for how in ['free','visits']:times(src,kind,6,how)
        else:
            kind,how,nb,n=arg.split(':')
            check(kind,int(nb),int(n),how)
