"""Conditionally calibrated discovery-only HZ survey, positive and inverted controls."""
from nr_controls import *
from sp_scan import injections
def calibrate(a,q,top,i):
    out=[]
    for days in (1,7,28):
        rows=nulldraw(a,q,top,days,draws=8191,seed=384401+211*i+days)
        for r in rows:
            r['adjusted']=min(1.,r['p']*3.);r['passes']=int(r['adjusted']<.05)
            out.append(r)
    return out
def basis(a,q):
    X=baseline(a.s);z=whiten(a.L,a.y);checks=[]
    for j in [0,len(q.p)-1,len(q.p)//2,int(np.argmax(q.gain))]:
        M=whiten(a.L,np.c_[X,signal(a.t,q.p[j])]);c=np.linalg.lstsq(M,z,rcond=None)[0]
        err=abs(a.rss-np.linalg.norm(z-M@c)**2-q.gain[j]);m=np.linalg.norm(c[-2:]-[q.bc[j],q.bs[j]])
        if err>1.e-6 or m>1.e-6:raise ValueError('algebra')
        checks.append(dict(star=a.s.star,P=q.p[j],gain_error=err,beta_error=m))
    return checks
def robustness(s,v,p,order,q):
    trials=[('main',m,None)for m in ('primary','simple','berv','activity','trends','rich','year','seasons','red','slow','stochastic','chromatic','norot','harmonic')]
    if s.star=='GJ9066':trials +=[('main',m,None)for m in ('gaia','polynomial','circular','flex')]
    if s.star in ROT:trials.extend(('main','primary',ROT[s.star]*u)for u in (.98,.995,1.005,1.02))
    trials.extend((k,'primary',None)for k in PIPES[1:])
    out=[]
    for rail,mode,period in trials:
        idx=s if rail=='main'else make(v,s.star,rail)[0]
        if idx is None or len(idx.t)<13:continue
        try:
            a=build(idx,mode,rotation=period);z=grid(a,p);j=z.gain.argmax()
        except ValueError:continue
        for k,t in enumerate(order[:3]):
            r=peak(a,p[t]);sig=sign(a,p[t],q.phase[t])
            out.append(dict(star=s.star,rank=k+1,pipe=rail,mode=mode,rotation=period or'',n=len(a.t),dof=a.dof,jitN=a.reml.get('NIRPS',''),jitH=a.reml.get('HARPS',''),
                            top=z.p[j],topStat=z.fraction[j],**r,**sig))
    return out
def diagnostics(s,p,q,order):
    out=[];values=[]
    for inst in np.unique(s.inst):
        ok=s.inst==inst
        if sum(ok)<12:continue
        z=subset(s,ok)
        for key in PROX:
            y=proxy(z,key,np.ones(len(z.t),bool))
            if y is None:continue
            a=build(z,'indicator',y=y)
            for k,i in enumerate(order[:3]):out.append(dict(star=s.star,instrument=inst,proxy=key,rank=k+1,corr=np.corrcoef(z.y,y)[0,1],**peak(a,p[i])))
    for field,groups in [('night',s.night),('20d',(s.night-min(s.night))//20)]:
        for n in np.unique(groups):
            m=groups!=n
            if sum(m)<14:continue
            a=build(subset(s,m))
            for k,t in enumerate(order[:3]):
                values.append(dict(star=s.star,P=p[t],rank=k+1,drop=field,id=n,removed=sum(~m),**sign(a,p[t],q.phase[t])))
    return out,values
def halfchecks(s,p,order):
    out=[];n=np.unique(s.night)
    season=n[1+np.argmax(np.diff(n))]
    for kind,mode in [('season',s.night<season),('date',s.night<=np.median(n)),('alternating',np.isin(s.night,n[::2])),('IR_train',s.inst=='NIRPS')]:
        if min(sum(mode),sum(~mode))<10:continue
        a=build(subset(s,mode));b=build(subset(s,~mode))
        for j,t in enumerate(order[:3]):
            r=peak(a,p[t]);out.append(dict(star=s.star,P=p[t],rank=j+1,split=kind,train=len(a.t),test=len(b.t),train_K=r['K'],train_Z=r['nominal'],train_phase=r['phase'],**sign(b,p[t],r['phase'])))
    return out
def run():
    rows,idx=load();data,_,_=extract_all(rows,idx);out=defaultdict(list)
    for i,name in enumerate(LIST[:3]):
        s,drop=make(data,name)
        if s is None or len(set(s.night))<15:print('insufficient',name);continue
        a=build(s);p=periods(s);q=grid(a,p);top=split_periods(p,q,s.t)
        out['algebra']+=basis(a,q);prob=calibrate(a,q,top,i);out['null']+=prob
        for rank,j in enumerate(top):
            ab=next(r for r in prob if r['rank']==rank+1 and r['days']==7)
            out['peaks'].append(dict(star=name,rank=rank+1,nights=len(set(s.night)),points=len(s.t),nfreq=len(p),jitterN=a.reml.get('NIRPS',''),jitterH=a.reml.get('HARPS',''),
                                     weekly=ab['p'],adjusted=ab['adjusted'],dof=a.dof,**peak(a,p[j])))
        idx0=top[0];record=out['peaks'][-len(top)]
        print(name,record['nights'],np.round([record[k]for k in ('P','K','msini','adjusted')],5),flush=True)
        out['injections']+=injections(a,q);out['stress']+=robustness(s,data,p,top,q)
        proxies,drop=diagnostics(s,p,q,top);out['proxy']+=proxies;out['delete']+=drop
        out['parts']+=halfchecks(s,p,top)
    for key,vs in out.items():
        if vs:write(N/(key+'.csv.gz'),vs)
if __name__=='__main__':run()
