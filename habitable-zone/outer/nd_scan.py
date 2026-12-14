"""All-frequency maxima, stress diagnostics and prior-period exclusions in discovery only."""
from nd_fit import *
OUT=ND/'results';NBOOT=4095;FAMILY=4;SEED=372511
gyro={BA:[130.,140.,142.,145.,150.],LA:[48.,55.,56.15,56.16,60.]}
orb={BA:[*KNOWN[BA],233.,232.8],LA:[*KNOWN[LA],12.946,3190.,215.,9.869,9.9]}
past={k:sorted({num(x['P'])for x in read(PLAN/'prior_periods.csv')if x['star']==k and x['kind'] in ('P_cand','glob_max_P','known_p')})for k in STARS}
def calibrate(g,k,kind,observed,n=NBOOT):
    rnd=np.random.default_rng(SEED+ACTIVE.index(k)*11+['gaussian','permutation','week','month','rotation','correlated'].index(kind))
    width={'week':7.,'month':28.,'rotation':ORI[k]}.get(kind);maxima=[]
    for i in range(0,n,96):
        ct=min(n-i,96)
        if kind in ('gaussian','correlated'):yy=rnd.standard_normal((ct,len(g.t)))
        elif kind=='permutation':
            yy=np.hstack([rnd.permuted(np.broadcast_to(a.z,(ct,a.n)),axis=1)for a in g.ls])
        else:
            left=np.floor((g.t[None,:]-g.t.min())/width+rnd.random((ct,1))).astype(int)
            signs=rnd.integers(0,2,size=(ct,left.max()+1))*2.-1.
            yy=np.take_along_axis(signs,left,axis=1)*g.y
        maxima.extend(np.sqrt(np.max((yy@g.c)**2+(yy@g.d)**2,axis=1)))
    prob=(1.+sum(np.asarray(maxima)>=observed))/(1.+n)
    return dict(star=k,kind=kind,n=n,period_grid=len(g.f),observed=observed,p99=np.quantile(maxima,.99),maximum=max(maxima),raw_p=prob,adjusted=min(1.,FAMILY*prob))
def aliases(star,g,q):
    out=[]
    for name,ors in [('rotation',gyro[star]),('orbital',orb[star]),('past',past[star]),('monthly',[29.530588,27.32166]),('year',[365.25])]:
        for p in ors:
            for h in ([1.,2.,3.,4.,5.,6.]if name=='rotation'else[.333333333333,.5,1.,2.,3.]if name=='orbital'else[1.,2.]):
                for d in [0.,1.,-1.,1.0027379,-1.0027379,-2.,-2.0054758]:
                    for y in range(-2,3):
                        shift=d+y/365.25;f=abs(h/p+shift)
                        if f<1.e-12:continue
                        distance=abs(f-1./q['P'])*g.span
                        if distance>7.:continue
                        w=abs(np.mean(np.exp(2j*np.pi*shift*(g.t-EPOCH))))
                        out.append(dict(star=star,tag=name,P0=p,h=h,daily=d,yearly=y,P=1./f,dT=distance,window=w,
                                        block=int(distance<=.85 and (w>.30 or name in ('orbital','past')))))
    for p0,p1 in ([(132.,152.)]if star==BA else[(54.,58.)]):
        for h in range(1,7):
            if p0/h<=q['P']<=p1/h:out.append(dict(star=star,tag='rotation interval',P0=np.mean([p0,p1]),h=h,daily=0.,yearly=0,P=q['P'],dT=0.,window=1.,block=1))
    inner=6.7392 if star==BA else 12.9394
    ratio=(q['P']/inner)**(2./3.)
    if abs(1.-ratio)/(.5*(1.+ratio))<5.*(((.19 if star==BA else 2.69)+max(q['M'],.1))*3.0035e-6/(3.*num(STAR[star]['st_mass'])))**(1./3.):
        out.append(dict(star=star,tag='five Hill radii',P0=inner,h=1.,daily=0.,yearly=0,P=q['P'],dT=0.,window=1.,block=1))
    return sorted(out,key=lambda r:r['dT'])
def first(star,g,tops):
    flags=[]
    for v in tops:
        al=aliases(star,g,v)
        v['prior']=int(any(x['block']for x in al))
        flags.append(al)
    j=next((n for n,r in enumerate(tops)if not r['prior']),0)
    return tops[j],flags[j]
def stress(sets,star,g,q):
    rows=[]
    for mode in ['base','quadratic','period','rotation','harmonics','full','activity','seasonal','red','red2','alternate','dvrms','equal','untrimmed','strict']:
        pipe=mode if mode in ['alternate','dvrms','equal','untrimmed','strict']else'primary'
        ls=problem(sets,star,'base'if pipe!='primary'else mode,pipe)
        if len(ls)!=len(g.ls):
            rows.append(dict(star=star,mode=mode,Q=0.,K=0.,M=0.,amp=0.,error=0.,z=0.,flip=0.));continue
        a=fit(ls,q['P']);rows.append(dict(star=star,mode=mode,Q=a['Q'],K=a['K'],M=a['M'],**project_phase(ls,q)))
    return rows
def diagnostic(g,q):
    rows=[]
    for a in g.ls:
        for name,v in a.s.act.items():
            y=np.asarray(v)
            if np.isfinite(y).sum()<.8*len(y)or np.nanstd(y)<1.e-9:continue
            z=np.nan_to_num((y-np.nanmean(y))/np.nanstd(y))
            ph=template(a.t,q['P']);n=np.column_stack([np.ones(a.n),a.t-np.mean(a.t)])
            b=ortho(n);phi=ortho(ph-b@(b.T@ph));r=z-b@(b.T@z)
            if np.std(r)<1.e-12:continue
            rows.append(dict(star=a.s.star,inst=a.s.inst,key=name,Q=np.linalg.norm(phi.T@r)/np.std(r),missing=int(sum(~np.isfinite(y)))))
    return rows
def transfer(g,q):
    rows=[]
    for i,a in enumerate(g.ls):
        ls=g.ls[:i]+g.ls[i+1:]
        if ls:
            d=fit(ls,q['P']);rows.append(dict(star=a.s.star,target=a.s.inst,from_part='other instrument',Q=d['Q'],K=d['K'],**project_phase([a],d)))
    x=[a.s for a in g.ls]
    parts=[]
    for side in [0,1]:
        ls=[]
        for s in x:
            m=s.t<=np.median(s.t)
            use=m if side==0 else~m
            if sum(use)>=12:ls.append(arm(slice_set(s,use)))
        parts.append(ls)
    for j in [0,1]:
        if not parts[j]or not parts[1-j]:continue
        d=fit(parts[j],q['P']);rows.append(dict(star=x[0].star,target='second half'if j==0 else'first half',from_part='earlier'if j==0 else'later',Q=d['Q'],K=d['K'],**project_phase(parts[1-j],d)))
    return rows
def leaveout(g,q):
    rows=[]
    for day in np.unique(np.floor(g.t)):
        ls=[]
        for a in g.ls:
            h=np.floor(a.t)!=day
            if h.all():ls.append(a)
            elif sum(h)>=12:ls.append(arm(slice_set(a.s,h)))
        if not ls:continue
        rows.append(dict(star=ls[0].s.star,deleted=int(day),**project_phase(ls,q)))
    return rows
def inject(star,g):
    # Opposing injections on fixed observational residuals. Count correct signed directions and recovered grid maxima.
    p=1./np.linspace(min(g.f),max(g.f),15)[1:-1];rows=[]
    for mass in (1.,3.,6.,10.):
        tests=[]
        for per in p:
            basis=np.vstack([project(a,template(a.t,per))for a in g.ls])
            for half in range(4):
                v=basis@np.array([np.sin(half*np.pi/4.),np.cos(half*np.pi/4.)])
                for sign in (1,-1):
                    w=sign*v;y=g.y+w*mass*strength(star,per)
                    tests.append((per,sign,y,y@w/np.linalg.norm(w)))
        Y=np.asarray([r[2]for r in tests]);score=np.hypot(Y@g.c,Y@g.d);idx=np.argmax(score,axis=1)
        for j,(per,sign,y,z)in enumerate(tests):
            i=idx[j];ok=abs(1./per-g.f[i])*g.span<=.5
            rows.append(dict(star=star,mass=mass,P=per,sign=sign,Q=score[j,i],Pmax=g.p[i],z=z,recovered=int(ok and score[j,i]>=6. and z>=5.)))
    return rows
def scan(sets,n=NBOOT):
    result=defaultdict(list);ctrl=controls(sets);result['controls']=ctrl
    typical={(BA,'N'):23,(BA,'V'):364,(LA,'N'):33,(LA,'V'):257}
    for k in STARS:
        ls=problem(sets,k)
        if len(ls)!=2:
            result['screen'].append(dict(star=k,period='',mass='',Q=0.,P_red='',Q_red=0.,max_p='',pass_all=0,failed='missing data'))
            continue
        g=grid(k,ls);gr=grid(k,problem(sets,k,'red'))
        peaks0=peaks(g);red=peaks(gr);q,al=first(k,g,peaks0);b,al2=first(k,gr,red)
        result['peaks']+=[dict(star=k,noise=name,**v)for name,a in [('base',peaks0),('red',red)]for v in a]
        result['noise']+=[dict(star=k,inst=a.s.inst,n=a.n,jitter=a.j,mad_white=mad(a.z),rank=a.q.shape[1])for a in ls]
        evidence=[calibrate(gr if kind=='correlated'else g,k,kind,b['gridQ']if kind=='correlated'else q['gridQ'],n)for kind in ['gaussian','permutation','week','month','rotation','correlated']]
        result['calibration']+=evidence
        st=stress(sets,k,g,q);di=diagnostic(g,q);tr=transfer(g,q);rem=leaveout(g,q)
        for name,a in [('stress',st),('activity',di),('aliases',al),('transfer',tr),('leaveout',rem),('injections',inject(k,g))]:result[name]+=a
        pp=max(r['adjusted']for r in evidence)
        passed={r['star']for r in ctrl if r['inst']=='combined'and r['passes']}
        gates=dict(full=all(a.n>=.75*typical[k,a.s.inst]for a in ls),
            controls=NE in passed and LA in passed and any(r['star']==NE and r['inst']=='N'and r['z']>0. for r in ctrl),
            interior=min(g.p)<q['P']<max(g.p),mass=0.<q['M']<=10.,Q=q['Q']>=6.,null=pp<.01,
            red=b['Q']>=5. and abs(1./b['P']-1./q['P'])*g.span<=.75,
            aliases=not bool(q['prior']or b['prior']),activity=len(di)>=5 and not any(x['Q']>=4. for x in di),
            stress=min(x['z']for x in st)>=3.,transfer=len(tr)>=4 and all(x['z']>0. for x in tr),
            leave=bool(rem)and min(x['z']for x in rem)>=4.)
        result['screen'].append(dict(star=k,period=q['P'],mass=q['M'],Q=q['Q'],P_red=b['P'],Q_red=b['Q'],max_p=pp,pass_all=int(all(gates.values())),failed=' '.join(t for t,y in gates.items()if not y)))
        print(result['screen'][-1],flush=True)
    return result
