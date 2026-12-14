"""Signed comparisons across sites and seasons with same-star-only activity diagnostics."""
from gg_test import *
def rivals(a,pk):
    p=pk['P'];f=1./p;T=np.ptp(a.t);rows=[]
    alternatives=[('day%+.6f/year%+d'%(d,y),abs(f+d+y/YEAR))for d in (-1.0027379093,-1.,0.,1.,1.0027379093)for y in range(-2,3)if d or y]
    alternatives.extend([('half',2.*f),('twice',.5*f)])
    for s in (29.530588853,27.32166,23.8,24.8,24.89,DISPUTED,*OLD):
        alternatives.append(('prior %.6f'%s,1./s))
    for rot in (23.8,24.89,ROT/2.):
        for harmonic in (.5,1.):
            for y in (-2,-1,0,1,2):
                alternatives.append(('rot%.2f/h%.1f/y%d'%(rot,harmonic,y),abs(harmonic/rot+y/YEAR)))
    for label,v in alternatives:
        if v<.0005 or abs(f-v)<.9/T:continue
        fits=[coef(a,1./u)for u in v+np.linspace(-.45,.45,9)/T if min(abs(u-1./ROT),abs(u-2./ROT))>1.e-8]
        best=max(fits,key=lambda r:r['Q']);h=wave(a.t,best['P'])
        X=a.A@h;s=a.A@(wave(a.t,p)@unit(pk));u=np.linalg.qr(X,mode='reduced')[0]
        rho=np.linalg.norm(u.T@s)/np.linalg.norm(s);v0=s-u@(u.T@s);z=a.r-u@(u.T@a.r)
        b=v0@z/(v0@v0);err=np.linalg.norm(z-v0*b)/np.sqrt((a.nu-3)*(v0@v0))
        rows.append(dict(other=label,period=best['P'],Qother=best['Q'],gain=pk['Q']**2-best['Q']**2,rho=rho,conditional=b/err))
    return rows
def fixed(a,pk,mode):
    return dict(mode=mode,n=a.n,**coef(a,pk['P']),**project(a,pk))
def compare(store,track,pk,cache):
    out=[]
    for mode in ['base','low','adaptive','free','altrot','byarm','prior','stationary','circular','johnson','later','fixed_early','fixed_late','split','indicators','doubt','trendless','drift','activity','season','quadratic','full','red7','red30','red90','qp']:
        key=(track,mode)
        if key not in cache:cache[key]=prepare(arms(store,track),mode)
        out.append(fixed(cache[key],pk,mode))
    for pipe in ['native','tight','loose','flat']:
        key=(track,pipe)
        if key not in cache:cache[key]=prepare(arms(store,track,pipe))
        out.append(fixed(cache[key],pk,pipe))
    return out
def transfers(store,pk,cache):
    ls=arms(store,'union');out=[]
    def fit(name,arms):
        if name not in cache:cache[name]=prepare(arms)
        return cache[name]
    def include(name,a,b,role):
        q=coef(b,pk['P']);result=project(a,q);own=project(b,pk)
        out.append(dict(role=role,name=name,other_Q=q['Q'],other_z=own['z'],**fixed(a,pk,'direct'),cross_z=result['z'],cross_flip=result['reverse']))
    for group in ['H','KJ','V']:
        a=fit(group,[x for x in ls if x.k in group]);b=fit('-'+group,[x for x in ls if x.k not in group])
        include(group,a,b,'instrument')
    for key in ['H1','H2']:
        h,=arms(store,'H');choose=(h.t<=2458460.)if key=='H1'else(h.t>2458460.)
        left=fit(key,[take(h,choose)]);right=fit('-'+key,[take(h,~choose),*ls[1:]])
        include(key,left,right,'season')
    include('optical',fit('optical',ls[1:]),fit('H',[ls[0]]),'pool')
    return out
def seasons(a,pk):
    n=np.floor((a.t-2457500.)/YEAR);out=[];u=unit(pk)
    w=a.A@(wave(a.t,pk['P'])@u);r=a.r
    for y in sorted(set(n)):
        idx=n==y
        out.append(dict(season=y,n=int(np.sum(idx)),contribution=w[idx]@r[idx]/np.linalg.norm(w),weight=w[idx]@w[idx]/(w@w),drop_z=(w[~idx]@r[~idx])/np.linalg.norm(w[~idx])/pk['noise']))
    return out
def indicators(store,pk):
    out=[];p=pk['P']
    for v in arms(store,'union'):
        if len(v.t)<16:continue
        t=v.t;s=(t-t.mean())/np.ptp(t)
        X=np.c_[np.ones(len(t)),s,s*s,wave(t,ROT),wave(t,ROT/2.),wave(t,YEAR)]
        X=np.c_[X,orbital(t,THETA['earlier'])]
        q=np.linalg.qr(X,mode='reduced')[0];project0=lambda a:a-q@(q.T@a)
        z=np.linalg.qr(project0(wave(t,p)),mode='reduced')[0];ry=project0(v.y)
        for name,w in v.act.items():
            h=vec(w)
            if h is None:continue
            r=project0(h);gain=np.sum((z.T@r)**2);corr=r@ry/max(1.e-12,np.linalg.norm(r)*np.linalg.norm(ry))
            test=np.sqrt((len(t)-X.shape[1]-2)*gain/max(1.e-12,r@r-gain))
            out.append(dict(arm=v.k,indicator=name,n=len(t),fraction=np.mean(np.isfinite(w)),Q=test,corr=corr))
    return out
def decide(pk,pr,sl,stress,split,act,rv,year,ok):
    hard=[x for x in stress if x['mode']in ('adaptive','altrot','byarm','prior','later','johnson','drift','activity','split','season','indicators','red7','red30','red90','qp','native','tight')]
    f=[z for z in split if z['role']=='instrument'];seasons0=[z for z in split if z['role']=='season']
    pool,=[z for z in split if z['role']=='pool'];hn,=[z for z in f if z['name']=='H']
    tests=dict(controls=ok,prior=not pk['veto'],mass=0.<pk['m']<=10.,signal=pk['Q']>=5.30,family=pr['p_adjusted']<.01,
        robust=min(z['z']for z in hard)>=2.8 and min(z['k']for z in hard)>.4*pk['K'],
        instruments=hn['cross_z']>=2. and pool['cross_z']>=1.75 and min(x['z']for x in f)>-1.5 and max(x['cross_z']for x in f if x['name']!='H')>=1.5,
        seasons=min(x['cross_z']for x in seasons0)>1. and min(x['drop_z']for x in year)>2.4,
        aliases=all(x['gain']>4. and x['conditional']>=3. for x in rv if x['rho']>.40 or x['Qother']>4.5),
        activity=not any(x['Q']>=4. and abs(x['corr'])>.25 for x in act),
        coverage=sl['R']>=3. and sl['last']>=2.4 and sl['shield']>=1. and sl['phase_max']<.15 and sl['bins']>=5)
    return dict(**pk,**pr,**sl,pass_all=int(all(tests.values())),failure=' '.join(k for k,v in tests.items()if not v))
def screen(store,n=NREP):
    out=defaultdict(list);out['planet_b'],ok=controls(store)
    gr={name:grid(prepare(arms(store,name)))for name in TRACKS}
    sim=nulls(gr,n);out['nulls']=sim;cache={};arms_cache={}
    for track,model in gr.items():
        a=model.a;best=peaks(model,track);out['peaks']+=best
        for p in [DISPUTED,23.8,24.8,ROT,ROT/2.,*OLD]:
            a0=prepare(arms(store,track),'free')if p in (ROT,ROT/2.)else a
            out['past'].append(dict(track=track,model=a0.mode,**coef(a0,p)))
        for pk in best:
            for z in aliases(a,pk['P']):out['aliases'].append(dict(track=track,rank=pk['rank'],P=pk['P'],**z))
        to_test=[v for v in best if v['rank']<=2 or v in [x for x in best if not x['veto']][:4]]
        for pk in to_test:
            k=dict(track=track,rank=pk['rank'],test_P=pk['P'])
            pr=fap(sim,pk['grid']);sl=coverage(a,pk)
            st=compare(store,track,pk,cache);tr=transfers(store,pk,arms_cache);act=indicators(store,pk)
            rv=rivals(a,pk);ys=seasons(a,pk)
            for key,rows in [('stress',st),('transfer',tr),('activity',act),('rivals',rv),('season',ys)]:
                out[key]+=[dict(**k,**x)for x in rows]
            out['verdict'].append(decide(pk,pr,sl,st,tr,act,rv,ys,ok))
    return out
