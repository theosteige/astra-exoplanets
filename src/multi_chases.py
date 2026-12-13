"""Interpret the LEO-Vetter local uniqueness test, not a replacement for it.
Reproduce its signed SES series and recover the nearest competing feature
at each event. Estimate diagnostic sensitivity conditional on the actual
observation pattern by rolling residuals per sector and injecting a transit.
The folded candidates and the noise parameters are held fixed in this test.
"""
from multi_subleo import *
from time import monotonic
from scipy.stats import binomtest
from scipy.special import ndtr
CH=U/'chases';CH.mkdir(exist_ok=True)
def extract(t,cfg='masked',nb=6,sc=1.):
    name=f'{t}_{sc:g}_{cfg}_{nb}'
    z=pd.read_csv(SUB/(name+'.csv')).iloc[0]
    a=pd.read_csv(SUB/(name+'_cycles.csv'))
    h=star(t)
    v=h.secs+(h.full if 'extra'in cfg else [])
    x,r,f,e,s=np.vstack([prepare_sample(t,si,cfg,nb)for si in sorted(v)]).T
    p=z.per;ep=z.epo;d=z.dur
    lo=np.searchsorted(x,x-.5*d)
    hi=np.searchsorted(x,x+.5*d,side='right')
    w=e**-2
    y=z.zpt-f
    cw=np.r_[0.,np.cumsum(w)]
    mu=(cw[hi]-cw[lo])*(z.sig_w**2/(hi-lo)+z.sig_r**2)**.5
    def series(y):
        cw=np.r_[0.,np.cumsum(w*y)]
        return (cw[hi]-cw[lo])/mu
    ss=series(y)
    rows=[]
    for q in a.itertuples():
        tc=ep+q.cycle*p
        j=np.argmin(abs(x-tc))
        h0=abs(x-tc)
        I=np.flatnonzero((h0>d)&(h0<.1*p)&(abs(ss)>.7*q.SES))
        chosen=I[np.argmin(h0[I])]if len(I)else -1
        m=(h0>d)&(h0<.1*p)
        k=np.argmax(abs(ss)*m)
        shift=(abs(x[chosen]-tc)/(.1*p))if chosen!=-1 else 1.
        assert abs(shift-q.chases)<1e-7,(name,q.cycle,shift,q.chases,tc,x[j])
        v=lc(t,int(s[chosen]if len(I)else s[j]))
        a0=abs(v.t-x[chosen])<.5*d
        row=dict(run=name,tic=t,cy=int(q.cycle),s=int(s[j]),tc=tc,ses=q.SES,chases=q.chases,rubble=q.rubble,
            shift=(x[chosen]-tc)if len(I)else np.nan,other=x[chosen]if len(I)else np.nan,
            other_sector=int(s[chosen])if len(I)else np.nan,other_ses=ss[chosen]if len(I)else np.nan,max_sector=int(s[k]),max_t=x[k],max_ses=ss[k],frac_sky=float(v.ok[a0].mean())if len(I)and any(a0)else np.nan,
            last_before=(x[j]-x[np.where(s==s[j])[0][0]]),last_after=(x[np.where(s==s[j])[0][-1]]-x[j]))
        rows.append(row)
    return z,pd.DataFrame(rows),(x,y,w,s,ss)
def forecast(t,cfg,nb,sc=1.,n=2048):
    z,d,a=extract(t,cfg,nb,sc)
    x,y,w,s,ss=a;h=star(t);m=cand(t)
    rows=[]
    for i,q in enumerate(d.itertuples()):
        ks=(s==q.s)
        xx=x[ks];yy=y[ks];ww=w[ks]
        exp=np.median(np.diff(xx))
        pred=template(m,delta(xx,z.per,z.epo),exp)*m.depth*1e-6
        resid=(yy-pred)*np.sqrt(ww)
        def sector_stats(gain):
            rng=np.random.default_rng(138427+i+int(q.s))
            group=abs(xx-q.tc)<.5*z.dur
            den=ww[group].sum()*np.sqrt(z.sig_w**2/sum(group)+z.sig_r**2)
            start=np.searchsorted(xx,xx-.5*z.dur)
            end=np.searchsorted(xx,xx+.5*z.dur,side='right')
            cw=np.r_[0.,np.cumsum(ww)]
            norm=(cw[end]-cw[start])*np.sqrt(z.sig_w**2/(end-start)+z.sig_r**2)
            dist=abs(xx-q.tc)/(.1*z.per)
            allv=np.flatnonzero((dist>z.dur/(.1*z.per))&(dist<1.))
            ids=allv[np.argsort(dist[allv])]
            k=np.arange(len(xx))
            res=[]
            for a in range(0,n,64):
                n0=min(64,n-a)
                obs=ww[None,:]*pred[None,:]*gain+np.sqrt(ww)[None,:]*resid[(k[None,:]+rng.integers(0,len(xx),(n0,1)))%len(xx)]
                ses=np.sum(obs[:,group],axis=1)/den
                tcs=np.c_[np.zeros(n0),np.cumsum(obs,axis=1)]
                loc=(tcs[:,end[ids]]-tcs[:,start[ids]])/norm[ids]
                hit=abs(loc)>.7*ses[:,None]
                p=np.argmax(hit,axis=1)
                ch=np.where(hit.any(1),dist[ids[p]],1.)
                res.extend(zip(ses,ch))
            return np.array(res)
        for gain in (0.,.8,1.,1.2):
            sim=sector_stats(gain)
            rows.append(pd.DataFrame(dict(tic=t,run=q.run,draw=np.arange(n),scale=gain,s=q.s,cy=q.cy,ses=sim[:,0],ch=sim[:,1],observed=q.chases,observed_ses=q.ses)))
    b=pd.concat(rows)
    summary=[]
    for gain,g in b.groupby('scale'):
        u=g.groupby('draw').ch.mean()
        summary.append(dict(run=z.run,tic=t,gain=gain,observed=d.chases.mean(),sim_mu=u.mean(),sim_sd=u.std(),q16=u.quantile(.16),q84=u.quantile(.84),rate_le_obs=(u<=d.chases.mean()+1e-8).mean(),fail_ch=(u<.78).mean(),n=len(u)))
    b.to_parquet(CH/(z.run+'.parquet'),index=False)
    print(z.run,round(d.chases.mean(),4),'fail at unit',round(summary[2]['fail_ch'],4),flush=True)
    return d,summary
if __name__=='__main__':
    events=[];summ=[]
    for t,cfg,n in [(J,'masked',6),(A,'masked',6),(A,'masked_extra',6),(J,'blind',6),(J,'sap',6),(A,'blind',6),(A,'sap',6),(J,'masked',3),(A,'masked',3)]:
        for s in ([1,1.5,3]if t==A else[1]):
            try:
                d,z=forecast(t,cfg,n,s)
                events.append(d);summ.extend(z)
                pd.concat(events).to_csv(CH/'nearest.csv',index=False)
                pd.DataFrame(summ).to_csv(CH/'power.csv',index=False)
            except Exception:traceback.print_exc(limit=4)

