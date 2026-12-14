"""Blind allocation search and discovery-only stress tests. No reserve selectors exist here."""
from yr_fit import *
OUT=YR/'results';NBOOT=4095;FAMILY=10;SEED=359625
def calibrate(g,k,kind,n=NBOOT):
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
    prob=(1.+sum(np.asarray(maxima)>=np.max(g.z)))/(1.+n)
    return dict(star=k,kind=kind,n=n,period_grid=len(g.f),observed=max(g.z),p99=np.quantile(maxima,.99),maximum=max(maxima),raw_p=prob,adjusted=min(1.,FAMILY*prob))
def aliases(star,g,q):
    out=[]
    for name,ors in [('rotation',ROT[star]),('orbital',BODIES[star]),('past',PRIOR[star]),('monthly',[29.530588,27.32166]),('year',[365.25])]:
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
    if star==S:
        for h in range(1,7):
            for d in [-2.,-2.0054758,-1.,-1.0027379,0.]:
                for y in range(-2,3):
                    v=[abs(h/p+d+y/365.25)for p in [2.685,2.718]]
                    if min(v)-1./g.span<=1./q['P']<=max(v)+1./g.span:
                        out.append(dict(star=star,tag='flare rotation range',P0=2.704,h=h,daily=d,yearly=y,P=q['P'],dT=0.,window=0.,block=1))
    if star==G and q['P']>=70.:
        out.append(dict(star=star,tag='rotation range',P0=77.8,h=1.,daily=0.,yearly=0,P=q['P'],dT=0.,window=0.,block=1))
    if star==A:
        ratio=(q['P']/86.58)**(2./3.)
        if abs(1.-ratio)/(.5*(1.+ratio))<5.*((25.+10.)*3.0035e-6/(3.*.58))**(1./3.):
            out.append(dict(star=star,tag='five Hill guard',P0=86.58,h=1.,daily=0.,yearly=0,P=q['P'],dT=0.,window=0.,block=1))
    return sorted(out,key=lambda r:r['dT'])
def stress(sets,star,g,q):
    rows=[]
    for mode in ['base','quadratic','period','rotation','harmonics','full','activity','seasonal','red','alternate','minus','ccf','equal','untrimmed']:
        if star!=S and mode in ['minus','ccf']:continue
        pipe=mode if mode in ['alternate','minus','ccf','equal','untrimmed']else'primary'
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
    for k in ACTIVE:
        ls=problem(sets,k)
        if not ls:
            result['screen'].append(dict(star=k,period='',mass='',Q=0.,P_red='',Q_red=0.,max_p='',pass_all=0,failed='missing data'))
            continue
        g=grid(k,ls);gr=grid(k,problem(sets,k,'red'))
        peaks0=peaks(g);red=peaks(gr);q=peaks0[0];b=red[0]
        result['peaks']+=[dict(star=k,noise=name,**v)for name,a in [('base',peaks0),('red',red)]for v in a]
        evidence=[calibrate(gr if kind=='correlated'else g,k,kind,n)for kind in ['gaussian','permutation','week','month','rotation','correlated']]
        result['calibration']+=evidence
        st=stress(sets,k,g,q);di=diagnostic(g,q);al=aliases(k,g,q);tr=transfer(g,q);rem=leaveout(g,q)
        for name,a in [('stress',st),('activity',di),('aliases',al[:45]),('transfer',tr),('leaveout',rem),('injections',inject(k,g))]:result[name]+=a
        pp=max(r['adjusted']for r in evidence)
        gates=dict(full=len(ls)==(1 if k==A else 2)and all(a.n>=.75*{(S,'SP'):92,(S,'VIS'):74,(A,'VIS'):172,(G,'VIS'):30,(G,'HN'):154}[k,a.s.inst]for a in ls),
            controls=any(x['star']==(C if k==S else k)and x['passes']for x in ctrl),
            interior=min(g.p)<q['P']<max(g.p),mass=0.<q['M']<=10.,Q=q['Q']>=6.,null=pp<.01,
            red=b['Q']>=5. and abs(1./b['P']-1./q['P'])*g.span<=.75,
            aliases=not any(v['block']for v in al),activity=not any(x['Q']>=4. for x in di),
            stress=min(x['z']for x in st)>=3.,transfer=len(tr)>=(2 if k==A else 4)and all(x['z']>0. for x in tr),
            leave=bool(rem)and min(x['z']for x in rem)>=4.)
        result['screen'].append(dict(star=k,period=q['P'],mass=q['M'],Q=q['Q'],P_red=b['P'],Q_red=b['Q'],max_p=pp,pass_all=int(all(gates.values())),failed=' '.join(t for t,y in gates.items()if not y)))
        print(result['screen'][-1],flush=True)
    return result
