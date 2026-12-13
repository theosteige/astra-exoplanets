"""Revisit a published ambiguous double dip on TOI-1449.

Condition on S54 and S74, using their joint timing distribution. Score *other*
observations for n elapsed orbits. Retrospective alias test, not a hold-out.
Each extra visit uses a separate marginalized GP and linear trend. Windows are
set by pair-only times. Shared pair samples propagate accumulated phase error.
For the wide scan fix the shape to the median pair profile. For the contenders
also integrate over the pair's uncertain shape by full time-domain evaluation.
"""
from multi_residual import *
from scipy.special import logsumexp,softmax
from scipy.optimize import brentq
from time import monotonic
O=U/'pair';O.mkdir(exist_ok=True)
def draws(n=4096,seed=21874):
    df=readdraw(J,'pair')
    df['ta']=df.epoch+28*df.period;df['tb']=df.epoch+42*df.period
    return df.sample(n=n,random_state=seed,replace=False).reset_index(drop=True)
def crossing(a,b,m,s):
    t=lc2(J,s)
    p=(b-a)/m
    for j in cycles(t,p,a,.69):
        if j==0 or j==m:continue
        yield j,a+p*j
def fetch(s,tc,j,how='sub',mode='pdc',degree=1,step=4,half=.68):
    # All times in nominal window, including edge visits. Do not bridge
    # substantial gaps by tying the background.
    v=lc2(J,s,mode)
    x=v.t-tc;ii=np.flatnonzero(v.ok&(abs(x)<half))
    if len(ii)<15:return
    groups=np.split(ii,np.flatnonzero(np.diff(x[ii])>.15)+1)
    for i in groups:
        if len(i)<max(14,6*step)or min(abs(x[i]))>.33:continue
        off=abs(x[i])>.255
        if off.sum()<max(9,3*step):continue
        f=np.median(v.y[i][off]);y=(v.y[i]/f-1.)*1e6/v.fac
        e=v.e[i]/f*1e6/v.fac
        close=(np.diff(x[i])<1.5*v.dt)&off[:-1]&off[1:]
        if sum(close)<6:continue
        sig=robust(np.diff(y)[close])/np.sqrt(2)
        if not sig>0:continue
        e*=max(.8,sig/np.median(e))
        mask=np.ones(len(i),bool)
        mask[1:-1]=(y[1:-1]-np.maximum(y[:-2],y[2:]))<8*sig
        i=i[mask];y=y[mask];e=e[mask]
        dt=step*v.dt
        gid=np.floor((v.t[i]-v.t[i[0]])/dt+.001).astype(int)
        den=np.bincount(gid,weights=e**-2)
        good=np.bincount(gid)>=max(1,.66*step)
        avg=lambda h:np.bincount(gid,weights=h*e**-2)[good]/den[good]
        xx=avg(x[i]);yy=avg(y);ee=den[good]**(-.5)
        if len(xx)<8:continue
        w=SimpleNamespace(tic=J,n=len(xx),s=s,tc=tc,x=xx,t=xx+tc,d=.19,cy=j,dt=dt,X=basis(xx,degree),y=yy,err=ee)
        w=prepare_known(w,how)
        if w is not None:yield w
def score(w,M,red='reference'):
    # M is model brightness loss in ppm, one column per model.
    ll=[]
    for a,r in grid(red):
        c,f=projector(w.x,w.X,w.err,a,r)
        z=f(np.column_stack([w.y,M]))
        l=c-.5*(z[:,0]@z[:,0])
        zm=z[:,1:]
        ll.append(l+np.r_[0.,-z[:,0]@zm-.5*np.einsum('ik,ik->k',zm,zm)])
    ll=logsumexp(ll,axis=0)
    return ll[1:]-ll[0]
def modelgrid(w,v,mids,sh,exact,red='reference'):
    if exact:
        vals=[]
        for i in range(0,len(sh),768):
            z=v.iloc[i:i+768]
            M=np.zeros((w.n,len(z)))
            for j,q in enumerate(z.itertuples()):
                x=w.x-sh[i+j]
                ok=abs(x)<.56*q.days+.5*w.dt
                if ok.any():M[ok,j]=-transit(x[ok],q.period,q.k,q.b,q.days,q.u,q.v,w.dt,5)
            vals.extend(score(w,M,red))
        return np.array(vals)
    step=3./1440.
    lags=np.arange(sh.min()-step,sh.max()+1.1*step,step)
    M=template(mids,(w.x[:,None]-lags).ravel(),w.dt).reshape(w.n,-1)*mids.depth
    L=score(w,M,red)
    return np.interp(sh,lags,L)
def logmean(x):return logsumexp(x)-np.log(len(x))
def neff(x):return 1./sum(softmax(x)**2)
def rank(nums,tag='wide',mode='pdc',how='sub',exact=False,degree=1,step=4,n=4096,seed=21874,red='reference',half=.68):
    v=draws(n,seed)
    a=v.ta.values;b=v.tb.values
    ma,mb=np.median(a),np.median(b)
    med=SimpleNamespace(**v.median(numeric_only=True).to_dict())
    rates=[];events=[];preds=[]
    start=monotonic()
    for m in nums:
        total=np.zeros(n);parts=[];count=0;hit=0
        for s in sorted(star(J).secs):
            for j,tc in crossing(ma,mb,m,s):
                sh=a+(b-a)*j/m-tc
                el=[];covered=0
                for w in fetch(s,tc,j,how,mode,degree,step,half):
                    arr=modelgrid(w,v,med,sh,exact,red)
                    if np.max(abs(arr))<1e-10:continue
                    el.append(arr)
                    covered+=sum(abs(w.x)<.5*med.days)*w.dt/med.days
                if not el:continue
                val=sum(el);total+=val;count+=1;hit+=covered>.4
                parts.append(val)
                events.append(dict(n=m,j=j,s=s,center=tc,q16=np.quantile(tc+sh,.16),q84=np.quantile(tc+sh,.84),coverage=covered,
                       marginal=logmean(val),median=np.median(val),best=max(val),weight_ess=neff(val)))
                if exact and m==14:
                    preds.append(pd.DataFrame(dict(j=j,s=s,ta=a,tb=b,tc=tc+sh,depth=v.depth,hours=v.hours,ll=val)))
        loo=[logmean(total-val)for val in parts]
        row=dict(n=m,P=(mb-ma)/m,visits=count,covered=hit,log_predict=logmean(total),typical=np.median(total),top=max(total),ess=neff(total),
            weakest=min(loo,default=0.),best_loo=max(loo,default=0.))
        rates.append(row)
        if m<=22 or m%10==0 or row['log_predict']>-2:print(tag,m,round(row['P'],6),count,hit,*(round(row[k],2)for k in ('log_predict','typical','top','ess','weakest')),round(monotonic()-start,1),flush=True)
        if m%10==0:pd.DataFrame(rates).to_csv(O/f'{tag}_rank.csv',index=False)
    pd.DataFrame(rates).to_csv(O/f'{tag}_rank.csv',index=False)
    pd.DataFrame(events).to_csv(O/f'{tag}_epochs.csv',index=False)
    if preds:pd.concat(preds).to_parquet(O/f'{tag}_forecast.parquet')
if __name__=='__main__':
    for z in sys.argv[1:]:
        if z=='wide':rank(range(1,141))
        elif z=='full':rank(range(1,24),'full',exact=True,n=3072)
        else:
            opts=dict(robust=dict(how='robust'),quad=dict(degree=2),sap=dict(mode='sap'),free=dict(how='free'),
               cut=dict(how='cut'),broad=dict(red='broad'),native=dict(step=1),widewin=dict(half=.9),tight=dict(half=.45),sap_free=dict(mode='sap',how='free'),dense=dict())
            rank([14],z,exact=True,n=16384 if z=='dense'else 4096,seed=31391,**opts[z])

