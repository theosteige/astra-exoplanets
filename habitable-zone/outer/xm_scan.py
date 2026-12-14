"""Single preselected optical or HPF discovery scan with fixed signed diagnostics."""
from xm_signal import *
SEED=206170335
BOOT=8191
FAMILY=24
OUT=XM/'analysis'
def grid(L,p):
    blocks=[]
    for a in L:
        arg=(a.t[:,None]-EPOCH)*((2*np.pi)/np.asarray(p)[None,:])
        xy=np.stack((np.sin(arg),np.cos(arg)),axis=-1).reshape(len(a.t),-1)
        blocks.append(project(a,xy))
    v=np.vstack(blocks);z=np.hstack([a.z for a in L])
    c=v[:,::2];d=v[:,1::2]
    c=c/np.linalg.norm(c,axis=0)
    d=d-c*np.sum(c*d,axis=0)
    if not np.all(np.linalg.norm(d,axis=0)>1.e-7):raise ValueError('rank')
    d=d/np.linalg.norm(d,axis=0)
    return Bag(p=np.asarray(p),c=c,d=d,z=z,L=L,Q=np.hypot(z@c,z@d),t=np.hstack([a.t for a in L]))
def search(L):
    k=L[0].s.host;lo,hi=PB[k]
    span=np.ptp(np.hstack([a.t for a in L]))
    p=1./np.linspace(1./hi,1./lo,1+int(np.ceil(20.*span*(1./lo-1./hi))))
    return grid(L,p)
def maxima(g,ct=10):
    q=g.Q;peaks=[]
    for i in np.argsort(-q):
        if (i and q[i-1]>q[i])or(i+1<len(q)and q[i+1]>q[i]):continue
        p=g.p[i]
        if any(abs(1./w['P']-1./p)*np.ptp(g.t)<1. for w in peaks):continue
        lim=(g.p[min(len(q)-1,i+1)],g.p[max(0,i-1)])
        fit=minimize_scalar(lambda x:-score(g.L,x)['Q'],method='bounded',bounds=lim,options={'xatol':1.e-9})
        if fit.success and -fit.fun>q[i]:p=fit.x
        peaks.append(dict(rank=len(peaks)+1,gridQ=q[i],**score(g.L,p)))
        if len(peaks)==ct:break
    return peaks
def calibration(g,k,noise,reps=BOOT):
    rng=np.random.default_rng(SEED+LIVE.index(k)*100+['gaussian','permuted','week','third','half','red'].index(noise))
    delta={'week':7.,'third':ROT[k]/3.,'half':ROT[k]/2.}.get(noise)
    mx=[];n=len(g.z)
    for start in range(0,reps,96):
        count=min(reps-start,96)
        if noise in ['gaussian','red']:y=rng.normal(size=(count,n))
        elif noise=='permuted':y=np.hstack([rng.permuted(np.broadcast_to(a.z,(count,len(a.z))),axis=1)for a in g.L])
        else:
            ix=np.floor((g.t[None,:]-g.t.min())/delta+rng.random((count,1))).astype(int)
            coins=rng.integers(0,2,size=(count,ix.max()+1))
            y=(2*np.take_along_axis(coins,ix,axis=1)-1)*g.z
        mx.extend(np.sqrt(np.max((y@g.c)**2+(y@g.d)**2,axis=1)))
    raw=(1.+np.sum(np.asarray(mx)>=np.max(g.Q)))/(1.+reps)
    return dict(host=k,noise=noise,draws=reps,grid=len(g.p),observed=np.max(g.Q),p95=np.percentile(mx,95.),p99=np.percentile(mx,99.),
                maximum=np.max(mx),raw=raw,adjusted=min(1.,raw*FAMILY))
def aliases(k,best,t):
    clk=next(q for q in read(XM/'clocks.csv')if q['name']==k)
    rows=[];span=np.ptp(t);f=1./best['P']
    for name,periods in [('orbit',clk['periods']),('rotation',clk['activity']),('month','29.530588 27.32166'),('season','365.25')]:
        for p in map(float,periods.split()):
            n=8 if k==G35 and name=='orbit' and p<250. else (4 if name=='rotation'else 3 if name=='orbit'else 2)
            for h in (list(range(1,n+1))+([.5,1./3.]if name=='orbit'else[])):
                for annual in range(-2,3):
                    for daily in [0.,1.,-1.,1.0027379,-1.0027379]:
                        shift=daily+annual/365.25
                        ft=abs(h/p+shift)
                        if ft<=0:continue
                        distance=abs(f-ft)*span
                        window=abs(np.mean(np.exp(2.j*np.pi*(t-EPOCH)*shift)))
                        veto=distance<.75 and (name=='orbit' or window>.35)
                        rows.append(dict(host=k,kind=name,period=p,h=h,year=annual,day=daily,alias=1./ft,distance=distance,window=window,veto=int(veto)))
    return sorted(rows,key=lambda x:(-x['veto'],x['distance']))[:20]
def activity(L,theta,best):
    peaks=[]
    for a in L:
        for name,v in a.s.act.items():
            idx=np.isfinite(v)
            if idx.sum()<max(18,.65*len(v))or np.std(v[idx])<=1.e-12:continue
            s=chop(a.s,idx);s.y=(v[idx]-np.median(v[idx]))/np.std(v[idx]);s.err=np.full(len(s.y),.25)
            b=model(s,theta,proxy=True);r=score([b],best['P']);w=phase([b],best)
            peaks.append(dict(host=s.host,arm=s.name,name=name,n=len(s.y),Q=r['Q'],phase=r['phase'],z=w['z'],opposite=w['opposite']))
    return peaks
def models(S,theta,mode='primary',controller=False):
    return [model(s,theta,mode,controller)for s in S]
def compare(L,theta,best):
    k=L[0].s.host;rows=[]
    def pair(label,a,b):
        u=score(a,best['P']);t=phase(b,u)
        rows.append(dict(host=k,test=label,train=sum(len(q.t)for q in a),valid=sum(len(q.t)for q in b),Q=u['Q'],K=u['K'],phase=u['phase'],**t))
    median=np.median(np.hstack([a.t for a in L]))
    def subset(cut):
        sel=[]
        for a in L:
            idx=cut(a.t)
            if idx.sum()>=16:sel.append(chop(a.s,idx))
        local=giant(sel[0])if k==G35 and sel else theta
        return models(sel,local)
    first=subset(lambda t:t<median);last=subset(lambda t:t>=median)
    if first and last:
        pair('early_late',first,last);pair('late_early',last,first)
    if len(L)==2:
        pair('HN_C',L[:1],L[1:]);pair('C_HN',L[1:],L[:1])
    return rows
def omitted(L,theta,best):
    k=L[0].s.host;all_days=set(int(np.floor(t-(.25 if k==L31 else 0.)))for a in L for t in a.t)
    rows=[]
    for day in sorted(all_days):
        q=[]
        for a in L:
            v=np.floor(a.t-(.25 if k==L31 else 0.))!=day
            q.append(model(chop(a.s,v),theta)if not v.all()else a)
        rows.append(dict(host=k,day=day,**phase(q,best)))
    return rows
def responses(k,data,theta,best):
    tests='constant quad floor rms annual harmonic activity rotation rotlo rothi deep gp gp_low gp_high gp_long gp_short'.split()
    tests+={G35:['literature','earlier','old_outer','poly_outer','outer_e','sine8'],G97:['literature','poly_outer'],G12:['no9'],L31:[]}[k]
    pipes=['untrimmed']+(['alternate']if k!=L31 else[])+(['author']if k==G12 else[])
    rows=[]
    for pipe,mode in [('primary',s)for s in tests]+[(s,'primary')for s in pipes]:
        S=data[k,pipe]
        if not S:continue
        th=giant(S[0])if k==G35 and pipe!='primary'else theta
        L=models(S,th,mode);r=score(L,best['P']);z=phase(L,best)
        rows.append(dict(host=k,pipe=pipe,mode=mode,arms='+'.join(a.s.name for a in L),n=sum(len(a.t)for a in L),**r,**z))
    return rows
def inject(g,k):
    # Exact conditional recovery in the whitened primary residuals, with both directions at each of eight phases.
    probes=np.geomspace(*PB[k],15)[1:-1]
    rows=[]
    for m in [1.,3.,5.,10.]:
        by=defaultdict(list)
        for p in probes:
            A=K(m,p,MSTAR[k]);angles=np.pi*np.arange(8)/8
            H=np.vstack([project(a,basis(a.t,p))for a in g.L])
            h=H@np.vstack([np.sin(angles),np.cos(angles)])*A
            for sign in [1,-1]:
                y=g.z[:,None]+sign*h
                z=np.sum(y*h,axis=0)/np.linalg.norm(h,axis=0)*sign
                Q=(y.T@g.c)**2+(y.T@g.d)**2;idx=Q.argmax(axis=1)
                ok=(abs(1./g.p[idx]-1./p)*np.ptp(g.t)<.5)&(np.sqrt(Q.max(axis=1))>=6.)&(z>0.)
                by[sign].extend(zip(z,ok))
        for direction,rec in by.items():
            rows.append(dict(host=k,mass=m,sign=direction,n=len(rec),median_z=np.median([float(q[0])for q in rec]),rate=np.mean([q[1]for q in rec])))
    return rows
def assess(obs,reps=BOOT):
    data,quality=samples(obs)
    tables=defaultdict(list);tables['quality']=quality
    for k in LIVE:
        S=data[k,'primary']
        if len(S)!=(2 if k==G12 else 1):raise ValueError('lost primary arm')
        theta=giant(S[0])if k==G35 else None
        if k==G35:tables['giant'].append(dict(zip(['P','Tp','e','omega','K'],theta)))
        L=models(S,theta);red=models(S,theta,'gp');g=search(L);gr=search(red)
        for a in L:
            tables['nuisance'].append(dict(host=k,arm=a.s.name,n=len(a.t),span=np.ptp(a.t),rank=a.q.shape[1],j=a.j,sumsq=a.z@a.z,df=len(a.t)-a.q.shape[1]))
        pk=maxima(g);best=pk[0]
        for r in pk:tables['peaks'].append(dict(host=k,**r))
        redbest=maxima(gr,1)[0]
        c=signed(models(S,theta,controller=True),lambda t:signature(k,t))
        ref={G12:.67,G35:71.84,G97:15.11,L31:23.4}[k]
        tables['control'].append(dict(host=k,expected=ref,**c,required=int(k in (G35,L31)),ok=int(c['z']>=4 and .5*ref<=c['signedK']<=1.5*ref)))
        nulls=[calibration((gr if mode=='red'else g),k,mode,reps)for mode in ['gaussian','permuted','week','third','half','red']]
        tables['nulls']+=nulls
        guards=aliases(k,best,g.t);tables['aliases']+=guards
        proxies=activity(L,theta,best);tables['proxies']+=proxies
        changes=responses(k,data,theta,best);tables['stress']+=changes
        split=compare(L,theta,best);tables['transfer']+=split
        deleted=omitted(L,theta,best);tables['deleted']+=deleted
        tables['injections']+=inject(g,k)
        sep=abs(1./redbest['P']-1./best['P'])*np.ptp(g.t)
        worst=max(x['adjusted']for x in nulls)
        alias=any(x['veto']for x in guards)
        proxy=max([x['Q']for x in proxies]+[0.])
        minz=min([x['z']for x in changes]+[np.inf])
        minloo=min(x['z']for x in deleted)
        minsplit=min([x['z']for x in split]+[np.inf])
        ok=dict(arms_pass=(k!=G12 or all(len(v['arms'].split('+'))==2 for v in changes)),Q_pass=best['Q']>=6.,mass_pass=0.<best['msini']<=10.,edge_pass=PB[k][0]<best['P']<PB[k][1],
                prob_pass=worst<.01,gp_pass=sep<.75 and redbest['Q']>=5.,alias_pass=not alias,proxy_pass=proxy<4.,
                stress_pass=minz>=3. and len(changes)>=16,loo_pass=minloo>=4.,transfer_pass=minsplit>0. and len(split)==(4 if k==G12 else 2))
        tables['summary'].append(dict(host=k,P=best['P'],Q=best['Q'],K=best['K'],eK=best['eK'],msini=best['msini'],eM=best['eM'],gpP=redbest['P'],gpQ=redbest['Q'],sep=sep,adj=worst,proxy=proxy,stress=minz,deleted=minloo,transfer=minsplit,
                gates=' '.join(name for name,val in ok.items()if not val),pass_star=int(all(ok.values()))))
    controls=all(r['ok']for r in tables['control']if r['required'])
    for v in tables['summary']:v.update(positive_control=int(controls),trigger=int(controls and v['pass_star']))
    return dict(tables)
def report(tables,dest):
    dest.mkdir(exist_ok=True)
    for k,v in tables.items():
        p=dest/(k+'.csv')
        if p.exists():raise RuntimeError('existing output '+str(p))
        if v:write(p,v)
    for r in tables['summary']:print(r['host'],*(round(r[key],5)for key in ['P','Q','msini','adj']),r['gates'],r['trigger'],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('allocation');p.add_argument('second')
    args=p.parse_args()
    report(assess(opened(args.allocation,args.second)),OUT)
