"""Time-series tests for the additional dips at TIC 262880065.
Test subdivisions of the measured separation and a fixed secondary diluted
by the single positive event. Discard short-period transits from comparisons.
"""
from tic262_fit import *
from tic197_aux import odds
from scipy.special import logsumexp
def table():
    a=[];ms={}
    for name in ('main','sap','quad','omit50','short','shortsap'):
        x=samples(name);ms[name]=SimpleNamespace(**x.median(numeric_only=True).to_dict())
        for key in ['epoch','period','depth','k','b','hours','ingress','rho']:
            z=x[key];l2,l,m,h,h2=z.quantile([.025,.16,.5,.84,.975])
            a.append(dict(name=name,key=key,m=m,lo=m-l,hi=h-m,q025=l2,q975=h2,runs=x.ensemble.nunique()))
    df=pd.DataFrame(a);df.to_csv(HOME/'summary.csv',index=False)
    print(df[df.name.isin(['main','short'])].round(6).to_string(index=False),flush=True)
    return ms
def template_c(w,m,dx=0.):
    return -transit(w.x-dx,m.period,m.k,m.b,m.days,m.u,m.v,exp=w.dt,n=max(5,int(w.dt*1440.)|1))
def measure(w,m,trace=False):
    g=template_c(w,m);base=dict(n=w.n,nl=w.left,nr=w.right,rel=(g@g)*w.dt/(m.depth*m.depth*m.days),ll=odds(w.t,w.y,w.err,g))
    if trace:
        a=evaluate(w,m.depth,model=g/m.depth)
        base.update({k:a[k]for k in ['depth','lo','hi','sc']})
        t=np.linspace(-.5,.5,101)*m.days
        L=np.array([odds(w.t,w.y,w.err,template_c(w,m,i))for i in t])
        base.update(dx=t[L.argmax()]*1440.,peak=L.max(),pred=logsumexp(L)-np.log(len(t)))
    return base
def run(ms,mode='pdc',mx=83):
    long=ms['main'];short=ms['short'];ref=ms['omit50']
    rows=[];table=[]
    for s in SECS:
        v=lc(T,s,mode)
        for n in range(-2,mx+1):
            if n>0:p=long.period/n;e=long.epoch;m=long
            elif n==0:p=short.period;e=short.epoch;m=short
            elif n==-1:p=short.period;e=long.epoch;m=long
            else:p=ref.period;e=ref.epoch;m=ref
            d=m.days
            for i in cycles(v,p,e,d):
                mid=e+i*p
                selected=(n>0 and s in OBS and i==OBS[s]*n)or(n==0 and s in [23,24])or(n==-1 and s==24 and i==0)or(n==-2 and s in [24,77])
                ok=abs(v.t-mid)<.5*d
                row=dict(mode=mode,s=s,nalias=n,p=p,i=i,mid=mid,selected=selected,incl=(ok&v.ok).sum(),ngood=(ok&v.valid).sum(),fraction=(ok&v.ok).sum()*v.dt/d,
                         phase=delta(mid,short.period,short.epoch)/short.period)
                if row['incl']>4:
                    w=vis(v,T,mid,d,i,fac=0. if n==0 else 1.8,binwin=3,width=min(3.,p*.44/d))
                    if w is not None:row.update(measure(w,m,(n<=1)))
                rows.append(row)
    df=pd.DataFrame(rows);df.to_csv(HOME/f'{mode}_epochs.csv',index=False)
    for n,g in df.groupby('nalias'):
        a=g[~g.selected]
        b=g[g.selected]
        table.append(dict(mode=mode,nalias=n,p=g.p.iloc[0],nextra=len(a),usable=a.ll.notna().sum(),good=sum(a.fraction>.75),miss=sum(a.ngood==0),
             ref=b.ll.sum(),gain=a.ll.sum(),best=a.ll.max(),worst=a.ll.min(),maxfrac=a.fraction.max(),rho=long.rho/n if n>=1 else np.nan))
    x=pd.DataFrame(table);x.to_csv(HOME/f'{mode}_aliases.csv',index=False)
    print(x.query('nalias<=1 or gain>-4').round(3).to_string(index=False),flush=True)
    print(df[(df.nalias<=1)&df.ll.notna()][['nalias','s','i','mid','fraction','depth','lo','hi','sc','ll','dx','peak']].round(3).to_string(index=False),flush=True)
    return df,x
if __name__=='__main__':
    m=table()
    for key in ('pdc','sap'):run(m,key,180)
